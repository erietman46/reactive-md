# e_E(t) of a task 8 campaign, the replica mean (from collect.py):
#     gnuplot -e "root='/scratch/$USER/no2-runs/task08-nvt-clusters'; n=256; dt='0.5'" plot_energy.gp
# writes <root>/energy/energy_N<n>.png.
if (!exists("n")) n = 256
if (!exists("dt")) dt = "0.5"
set terminal png size 1000,650
set output sprintf("%s/energy/energy_N%d.png", root, n)
set title sprintf("N = %d, dt = %s fs: conserved energy, mean over replicas", n, dt)
set xlabel "t / tau"
set ylabel "e_E = (E(t) - E(0)) / (N epsilon)"
set grid
# Columns: time_ps, time_tau, NVT_eE, NVT_eE_sem (the standard error).
plot sprintf("%s/energy/energy_N%d_dt%sfs.dat", root, n, dt) using 2:3 with lines title "NVT"
