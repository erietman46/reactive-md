"""Run LAMMPS on the state of a data file (h5_to_data.py) with the model
of an `mc` input, and save what the comparison needs as .npz:

    python run_lammps.py single input.json state.data single.npz
    python run_lammps.py nve input.json state.data nve.npz STEPS DT FRAME_EVERY

The molecules: a core (type 1) and a patch (type 2) joined by one
bond of `bond_style zero` at the bond length, held by `fix rattle`
(SHAKE positions plus RATTLE velocities; LAMMPS solves a two-atom
cluster in closed form, so the tolerance is not reached for, it is met
to rounding). The Lennard-Jones limit of the anchor potential is
shifted-force LJ between the cores (`pair_style lj/smooth/linear`, cut
at `Cutoff`), epsilon 0 for every pair with a patch, and no
intramolecular pair (`special_bonds lj 0 0 0`).

`single`: the potential energy, the pair forces and the pair virial
tensor without constraints, then the virial of `fix rattle` at a
sequence of shrinking time steps (`run 0`: SHAKE solves for the
positions one time step ahead, so its multipliers approach those of the
continuous dynamics, the ones `mc` reports, as the step goes to 0).

`nve`: `STEPS` steps of `DT` fs of `fix nve` + `fix rattle`; per step the
energies, the temperature (and so its degrees of freedom), the LAMMPS
pressure tensor and the pair virial; every `FRAME_EVERY` steps the
per-molecule sums of the molecular pressure and the unwrapped sites.

Units as LAMMPS writes them (real: kcal/mol, atm); the comparison
converts (common.py).

Run it on 8 MPI ranks (`mpiexec -n 8 python run_lammps.py ...`, a 2 x 2
x 2 grid of subdomains). On one rank fix rattle mishandles a molecule
whose two atoms the same rank owns across a periodic boundary (see
README.md): its velocity correction is applied twice. With at least
two ranks along every axis no rank owns both atoms of such a molecule.
"""

import sys

import numpy as np
from lammps import lammps

from common import KB_KCAL, LAMMPS_BOLTZ, model


def start(input_json, data, timestep):
    """A LAMMPS instance holding the molecules of `data` and the model of
    `input_json`, without constraints yet."""
    m = model(input_json)
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none", "-nocite"])
    epsilon = m["epsilon"] * KB_KCAL
    lmp.commands_string(f"""
        units real
        atom_style bond
        atom_modify map array sort 0 0.0
        boundary p p p
        read_data {data}
        pair_style lj/smooth/linear {m['cutoff']!r}
        pair_coeff 1 1 {epsilon!r} {m['sigma']!r}
        pair_coeff 1 2 0.0 {m['sigma']!r}
        pair_coeff 2 2 0.0 {m['sigma']!r}
        bond_style zero
        bond_coeff 1 {m['bond_length']!r}
        special_bonds lj 0.0 0.0 0.0
        neighbor 2.0 bin
        neigh_modify every 1 delay 0 check yes
        timestep {timestep!r}
        compute pair_virial all pressure NULL pair
        compute full_virial all pressure NULL virial
        thermo_style custom step pe ke etotal temp press
        thermo_modify norm no
        thermo 1
    """)
    return lmp


def gather(lmp, name, count):
    """A per-atom property in the order of the atom IDs."""
    kind = 0 if name == "image" else 1
    values = np.ctypeslib.as_array(lmp.gather_atoms(name, kind, count))
    return values.reshape(-1, count) if count > 1 else values


def unwrapped(lmp):
    """The unwrapped site positions in the order of the atom IDs."""
    x = gather(lmp, "x", 3)
    image = gather(lmp, "image", 1).astype(np.int64)
    flags = np.column_stack(
        [(image & 1023) - 512, (image >> 10 & 1023) - 512, (image >> 20) - 512]
    )
    box = lmp.extract_box()
    length = np.array(box[1]) - np.array(box[0])
    return x + flags * length


def vector(lmp, compute, length=6):
    """A global vector of a compute (a pressure: xx yy zz xy xz yz)."""
    return np.array([lmp.extract_compute(compute, 0, 1)[k] for k in range(length)])


def volume(lmp):
    box = lmp.extract_box()
    return float(np.prod(np.array(box[1]) - np.array(box[0])))


def save(lmp, out, **arrays):
    """Write `arrays` to `out` from MPI rank 0 only."""
    if lmp.extract_setting("world_rank") == 0:
        np.savez(out, **arrays)


def single(input_json, data, out):
    """Check 1: one configuration, no time step taken."""
    lmp = start(input_json, data, 1.0)
    lmp.command("run 0")
    result = {
        "pe": lmp.get_thermo("pe"),
        "ke": lmp.get_thermo("ke"),
        "volume": volume(lmp),
        "positions": unwrapped(lmp),
        "velocities": gather(lmp, "v", 3),
        "forces": gather(lmp, "f", 3),
        "pair_pressure": vector(lmp, "pair_virial"),
    }
    lmp.close()

    # The constraint virial: what fix rattle adds to the full virial.
    timesteps = [1.0, 0.1, 0.02, 0.01, 1e-3, 1e-4]
    rattle, press = [], []
    for dt in timesteps:
        lmp = start(input_json, data, dt)
        lmp.command("fix rigid_bonds all rattle 1e-12 100 0 b 1")
        lmp.command("run 0")
        rattle.append(vector(lmp, "full_virial") - vector(lmp, "pair_virial"))
        press.append(vector(lmp, "thermo_press"))
        dof = 2.0 * lmp.get_thermo("ke") / (lmp.get_thermo("temp") * LAMMPS_BOLTZ)
        if dt != timesteps[-1]:
            lmp.close()
    save(
        lmp,
        out,
        **result,
        rattle_temperature_dof=dof,
        rattle_timesteps=np.array(timesteps),
        rattle_pressure=np.array(rattle),
        rattle_press=np.array(press),
    )
    lmp.finalize()  # also MPI_Finalize: without it mpiexec kills the ranks at exit


# The tables of `nve`, column by column: a name and the LAMMPS quantity.
#
# Every step: LAMMPS's energies (kcal/mol) and temperature (K), its
# pressure tensor (atm) and the pair part of it (atm).
#
# Every FRAME_EVERY steps, per-molecule sums over the cores (atom
# variables below): sum_i e_i (x) F_i (kcal/mol; e_i the COM seen from
# the core, F_i the force on molecule i, in which the constraint forces
# cancel), the COM kinetic tensor sum_i M V_i (x) V_i (g/mol A^2/fs^2)
# and the largest bond component of the relative site velocity,
# d.(v_p - v_c)/|d| (A/fs), which the velocity constraint holds at 0.
# They need the chunk computes, a dozen MPI reductions each step they
# are evaluated, too slow to take every step with more ranks than cores.
VOIGT = ("xx", "yy", "zz", "xy", "xz", "yz")
THERMO_COLUMNS = (
    [("pe", "c_thermo_pe"), ("ke", "v_ke"), ("etotal", "v_etotal"), ("temp", "c_thermo_temp")]
    + [(f"press_{c}", f"c_thermo_press[{k + 1}]") for k, c in enumerate(VOIGT)]
    + [(f"pair_{c}", f"c_pair_virial[{k + 1}]") for k, c in enumerate(VOIGT)]
)
MOLECULE_SUMS = [f"com_force_{a}{b}" for a in "xyz" for b in "xyz"] + [
    f"com_kinetic_{c}" for c in VOIGT
]
MOLECULE_COLUMNS = [(name, f"c_molecule_sums[{k + 1}]") for k, name in enumerate(MOLECULE_SUMS)] + [
    ("bond_velocity", "c_bond_velocity")
]


def molecule_sums(lmp, m):
    """The computes of MOLECULE_COLUMNS: chunks by
    molecule give every atom the COM, the COM velocity and the total
    force of its molecule; the cores (type 1) sum or bound them."""
    mass = m["core_mass"] + m["patch_mass"]
    lmp.commands_string(f"""
        compute molecule all chunk/atom molecule
        compute com_chunk all com/chunk molecule
        compute vcm_chunk all vcm/chunk molecule
        compute site_force all property/atom fx fy fz
        compute unwrapped all property/atom xu yu zu
        compute force_chunk all reduce/chunk molecule sum c_site_force[*]
        compute com all chunk/spread/atom molecule c_com_chunk[*]
        compute vcm all chunk/spread/atom molecule c_vcm_chunk[*]
        compute force all chunk/spread/atom molecule c_force_chunk[*]
        variable core atom type==1
    """)
    axes = {"x": 1, "y": 2, "z": 3}
    for a, k in axes.items():
        lmp.command(f"variable e{a} atom v_core*(c_com[{k}]-c_unwrapped[{k}])")
        lmp.command(f"variable w{a} atom v_core*(c_vcm[{k}]-v{a})")
    for a, i in axes.items():
        for b, j in axes.items():
            lmp.command(f"variable com_force_{a}{b} atom v_e{a}*c_force[{j}]")
    for a, b in VOIGT:
        lmp.command(f"variable com_kinetic_{a}{b} atom v_core*{mass!r}*c_vcm[{axes[a]}]*c_vcm[{axes[b]}]")
    # One compute for all sums: one MPI reduction per step, not fifteen.
    sums = " ".join(f"v_{name}" for name in MOLECULE_SUMS)
    lmp.command(f"compute molecule_sums all reduce sum {sums}")
    # d = (M / m_p) e and v_p - v_c = (M / m_p) (V - v_c).
    scale = (mass / m["patch_mass"]) ** 2 / m["bond_length"]
    lmp.command(f"variable bond_velocity atom abs({scale!r}*(v_ex*v_wx+v_ey*v_wy+v_ez*v_wz))")
    lmp.command("compute bond_velocity all reduce max v_bond_velocity")


def read_frames(path, natoms):
    """The unwrapped positions of every frame of a `dump custom ... id xu
    yu zu` sorted by id: one array of frames x atoms x 3."""
    with open(path) as f:
        lines = f.read().split("\n")
    frames = []
    for k, line in enumerate(lines):
        if line.startswith("ITEM: ATOMS"):
            atoms = lines[k + 1 : k + 1 + natoms]
            frames.append([[float(x) for x in a.split()[1:]] for a in atoms])
    return np.array(frames)


def table(lmp, name, every, columns, out):
    """A `fix ave/time` writing `columns` every `every` steps to a file."""
    values = " ".join(q for _, q in columns)
    lmp.command(f'fix {name} all ave/time {every} 1 {every} {values} file {out}.{name} format " %.17g"')


def nve(input_json, data, out, steps, dt, frame_every):
    """Check 2: an NVE run, sampled after every step."""
    m = model(input_json)
    lmp = start(input_json, data, dt)
    lmp.command("fix integrate all nve")
    lmp.command("fix rigid_bonds all rattle 1e-12 100 0 b 1")
    lmp.commands_string("""
        variable ke equal ke
        variable etotal equal pe+ke
    """)
    molecule_sums(lmp, m)
    table(lmp, "thermo", 1, THERMO_COLUMNS, out)
    table(lmp, "molecules", frame_every, MOLECULE_COLUMNS, out)
    lmp.commands_string(f"""
        dump frames all custom {frame_every} {out}.frames id xu yu zu
        dump_modify frames sort id format float %.17g
        thermo 1000
        run {steps}
    """)
    if lmp.extract_setting("world_rank") == 0:
        thermo, molecules = (np.loadtxt(f"{out}.{name}") for name in ("thermo", "molecules"))
        save(
            lmp,
            out,
            dt=dt,
            volume=volume(lmp),
            steps=thermo[:, 0],
            thermo=thermo[:, 1:],
            thermo_columns=np.array([name for name, _ in THERMO_COLUMNS]),
            molecule_steps=molecules[:, 0],
            molecules=molecules[:, 1:],
            molecule_columns=np.array([name for name, _ in MOLECULE_COLUMNS]),
            frames=read_frames(f"{out}.frames", lmp.get_natoms()),
            frame_every=frame_every,
        )
    lmp.finalize()  # also MPI_Finalize: without it mpiexec kills the ranks at exit


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "single":
        single(*args)
    elif mode == "nve":
        input_json, data, out, steps, dt, frame_every = args
        nve(input_json, data, out, int(steps), float(dt), int(frame_every))
    else:
        sys.exit(__doc__)
