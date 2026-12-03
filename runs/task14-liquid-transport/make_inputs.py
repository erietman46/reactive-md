#!/usr/bin/env python3
"""Write the inputs of the liquid N2O4 transport sweep (the NO2 anchor model).

    python3 make_inputs.py OUT_DIR            # the sweep
    python3 make_inputs.py OUT_DIR --check    # the test first: 2 x 1 ns per temperature
    python3 make_inputs.py OUT_DIR --test     # every run, a few hundred steps

The saturated liquid at the temperatures where it is measured (Larrain and
Bonilla, OSTI 4388791 (1974), 261.9 to 294.3 K), each at its measured
density rho = 2.12231 - 0.0023077 T g/cm^3 (T in K; their fit, mainly to
Mittasch, Kuss and Schlueter 1927), counted in NO2 units (46.0055 g/mol):
rho* = 1.03 at 262 K down to 0.98 at 294 K, about the density at which
the Lennard-Jones fluid freezes. The same runs as task 11
(../task11-viscosity, whose functions this file reuses): AVBMC Monte Carlo
for the start state, then SVR for EQUILIBRATION_PS and NVE with the
viscosity, thermal-conductivity, diffusion, VACF and cluster samplers.

  mc/T<T>_r<k>    AVBMC Monte Carlo of 256 molecules at T and its density
  md/T<T>_r<k>    the transport run from mc/ of the same name

--check (its own OUT_DIR) runs 2 replicas of 1 ns at every temperature:
check.py then says whether the model is still a liquid there (the MSD
must grow without bound) and how long the runs of the sweep must be for
the error bars it is asked for. The sweep's PRODUCTION_PS below is a
guess until then.
"""

import importlib.util
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "md"))
sys.path.insert(0, str(HERE))
from experiment import density_g_cm3  # noqa: E402
from template import load_mc_template, load_template, production_time_step_fs, write_run, write_tasks  # noqa: E402

spec = importlib.util.spec_from_file_location("task11", HERE.parent / "task11-viscosity" / "make_inputs.py")
task11 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(task11)

TEMPERATURES_K = [262.0, 270.0, 278.0, 286.0, 294.0]
MOLAR_MASS = 46.0055  # g/mol, NO2
AVOGADRO = 6.02214076e23
REPLICAS = {"production": 4, "check": 2, "test": 1}
FIRST_SEED = 20261201
LENGTHS = {
    "production": {"mc": (100000, 10000), "equilibration_ps": 20.0, "production_ps": 5000.0},
    "check": {"mc": (100000, 10000), "equilibration_ps": 20.0, "production_ps": 1000.0},
    "test": {"mc": (100, 100), "equilibration_ps": 0.02, "production_ps": 0.05},
}


def rho_star(t, sigma_a):
    """The measured density as NO2 units per sigma^3."""
    per_a3 = density_g_cm3(t) / MOLAR_MASS * AVOGADRO * 1e-24
    return per_a3 * sigma_a**3


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(args) != 1:
        sys.exit(__doc__)
    root = Path(args[0])
    profile = "test" if "--test" in sys.argv else "check" if "--check" in sys.argv else "production"
    lengths = LENGTHS[profile]
    dt = production_time_step_fs()
    mc_base, md_base = load_mc_template(), load_template()
    sigma = md_base["Components"][0]["ForceField"]["Parameters"]["Sigma"]
    tasks, seed = {}, FIRST_SEED
    for t in TEMPERATURES_K:
        rho = round(rho_star(t, sigma), 5)
        for r in range(1, REPLICAS[profile] + 1):
            name = f"T{t:g}_r{r:02d}"
            mc = task11.monte_carlo(mc_base, rho, lengths["mc"], seed)
            mc["ExternalTemperature"] = t
            mc["Description"] = (
                f"Liquid N2O4 start state: {task11.MOLECULES} rigid NO2, NVT AVBMC Monte Carlo at {t:g} K, "
                f"rho* = {rho:g} ({density_g_cm3(t):.4f} g/cm^3, measured), seed {seed}"
            )
            write_run(root, "mc", name, mc, tasks)
            restart = f"../../mc/{name}/output.h5"
            md = task11.transport(md_base, rho, lengths, seed + 1, restart, dt)
            md["ExternalTemperature"] = t
            md["Description"] = (
                f"Liquid N2O4 transport: {task11.MOLECULES} rigid NO2 at {t:g} K, rho* = {rho:g} "
                f"({density_g_cm3(t):.4f} g/cm^3, measured), from {restart}: SVR for "
                f"{lengths['equilibration_ps']:g} ps, then {lengths['production_ps']:g} ps of NVE at dt = {dt} fs; "
                f"seed {seed + 1}"
            )
            write_run(root, "md", name, md, tasks)
            seed += 2
        print(f"T = {t:g} K: {density_g_cm3(t):.4f} g/cm^3, rho* = {rho:g}")
    write_tasks(root, tasks)
    print(f"{profile}: {REPLICAS[profile]} replicas, MD of {lengths['equilibration_ps']:g} + "
          f"{lengths['production_ps']:g} ps at dt = {dt} fs")


if __name__ == "__main__":
    main()
