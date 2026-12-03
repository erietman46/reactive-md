# Building and running

## Building

```sh
cargo build --release
```

The binary is `target/release/mc`. No HDF5 C library is needed: the
HDF5 writer is pure Rust.

`.cargo/config.toml` builds for the CPU of the build machine
(`-C target-cpu=native`). On c109 (AMD EPYC 9754) this is 24-29% faster
in molecular dynamics and 26% faster in Monte Carlo than the plain
x86-64 build, but the binary runs only on CPUs with the same instruction
sets. The `RUSTFLAGS` environment variable replaces this setting.

For a cluster of mixed nodes, build a portable set:

```sh
scripts/build-portable.sh [dir]   # default dir: target/portable; x86-64 Linux only
```

It builds the whole binary once per x86-64 level and a launcher. Keep
the four files together:

| File | Runs on |
|------|---------|
| `mc-x86-64` | any x86-64 CPU |
| `mc-x86-64-v3` | CPUs with AVX2 |
| `mc-x86-64-v4` | CPUs with AVX-512 |
| `mc` | the launcher: runs the widest binary the CPU supports |

`mc --print-level` names the level the launcher would pick;
`MC_CPU_LEVEL=x86-64-v3 mc ...` forces one. The stdout report names the
instruction set of the binary that ran (`instruction_set`).

## Running

```sh
./target/release/mc [path/to/input.json]   # default: input.json in the working directory
```

The input file is the only argument. The run writes every output file
into the working directory, so run each job in a directory of its own.
The report goes to stdout. See [outputs.md](outputs.md) for the files
and [input-reference.md](input-reference.md) for the input.

## Stopping early

A run that cannot finish closes like a completed one, with the cycles it
completed: the end-of-stage tables, the averages, `output.h5` with its
`final_state`, the final coordinates and the stdout report.

- **Interrupted.** SIGTERM (a batch scheduler at its time limit,
  `kill`), SIGINT (Ctrl-C), SIGUSR1 (an early warning, for example SLURM
  `--signal=USR1@120`) or SIGHUP (the terminal or ssh session of the run
  closed) stops the run after the cycle in progress. The final state is
  the state of the last cycle. A second signal exits at once, without
  the outputs.
- **Failed.** An illegal state stops a cycle: a blown-up MD time step, a
  volume move below twice the cut-off, a non-finite energy, or any other
  error. The boxes go back to the restart point kept in memory, and the
  run closes with that state. The restart point is the last trajectory
  cycle (every `Trajectory.Frequency`-th cycle of each stage), or,
  without a trajectory, the last observed cycle (see below). The cycles
  since then are lost from the final state, but not from the tables.

### Observed cycles

The run inspects its state only at *observed* cycles: a samples row, a
sampler due, a stdout line (every `PrintFrequency` cycles), a trajectory
frame, or the end of a stage. Only there does it compute the output
energies and the coordination virial and run the molecular dynamics
blow-up check, so their cost follows the output frequencies rather than
the number of cycles.

The averages are due every cycle by default
(`Sampling.Averages.Frequency` 1), which makes every cycle observed. A
larger frequency leaves the cycles between unobserved, as LAMMPS
computes its thermo output only every `thermo` steps.

### Status and exit code

The status is reported in the `Status` section at the end of the stdout
report and in the root attributes of `output.h5` (`running` while the
run writes it).

| Exit code | Status |
|-----------|--------|
| 0 | completed |
| 1 | failed |
| 2 | interrupted |

## Continuing a run

Restart from a copy of the final state, with the cycles still to run:

```sh
cp output.h5 restart.h5
# in the input: "RestartFile": "restart.h5"
```

The new run writes `output.h5` anew, so a run refuses to restart from
that file itself. The random stream, the move steps the equilibration
adjusted and the energy the thermostat removed also continue from the
file. Chained runs therefore draw the numbers of one long run, and the
conserved energy continues without a jump. See `RestartFile` in the
[input reference](input-reference.md#the-run).
