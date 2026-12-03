# The conserved energy against time, one panel per ensemble, one line per
# time step (the replica mean from collect.py):
#     gnuplot -e "root='/scratch/$USER/no2-runs/campaign-A'; n=256" plot_energy.gp
# writes <root>/energy/energy_N<n>.png.
if (!exists("n")) n = 256
dts = "0.25 0.5 1.0 2.0"
file(dt) = sprintf("%s/energy/energy_N%d_dt%s.dat", root, n, dt)

set terminal png size 1400,600
set output sprintf("%s/energy/energy_N%d.png", root, n)
set multiplot layout 1,2 title sprintf("N = %d: conserved energy, mean over replicas", n)
set xlabel "t (ps)"
set ylabel "E_{cons}(t) - E_{cons}(0) (K per molecule)"
set key top left
set grid
# Columns: time_ps, NVE_dE_K, NVE_sem_K, NVT_dE_K, NVT_sem_K.
set title "NVE"
plot for [dt in dts] file(dt) using 1:2 with lines title sprintf("dt = %s fs", dt)
set title "NVT (SVR; the conserved energy includes the thermostat's work)"
plot for [dt in dts] file(dt) using 1:4 with lines title sprintf("dt = %s fs", dt)
unset multiplot
