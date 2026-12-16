# Local pilots (development container, NOT production results)

Outputs of the short local runs described in `../IMPLEMENTATION_REPORT.md`
§3, kept so the numbers quoted there can be inspected: Stage-1 MC (2
replicas × 2·10⁴ cycles) and time-step scans for D3/ΔW = 7, 9; Stage-2
kinetics pilots (2 replicas × 1500 τ at ρ = 0.01); the Stage-3 monatomic LJ
benchmark (4 replicas × 20 000 τ). They are far below the statistics the
gates require and must not be used as results. The cluster runs write the
same files under `$PATCHY_RUNS/stage*/`.
