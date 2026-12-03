# e_E(t) of task 8, the replica mean per series (from collect.py):
#     gnuplot -e "root='/scratch/$USER/no2-runs/task08-nvt-clusters'; n=256" plot_energy.gp
# writes <root>/energy/energy_N<n>.png from energy_N<n>_<series>.dat
# (columns time_ps, time_tau, eE, eE_sem).
if (!exists("n")) n = 256
set terminal png size 1000,650
set output sprintf("%s/energy/energy_N%d.png", root, n)
set title sprintf("N = %d: conserved energy, mean over the replicas", n)
set xlabel "t / tau of the production"
set ylabel "e_E = (E(t) - E(0)) / (N epsilon), E(0) per series"
set grid
f(s) = sprintf("%s/energy/energy_N%d_%s.dat", root, n, s)
plot f("mainA") using 2:3 with lines title "mainA, dt* = 1.25e-4 (0-300 tau)", \
     f("mainB") using ($2 + 300):3 with lines title "mainB, dt* = 1.25e-4 (300-1200 tau)", \
     f("control") using 2:3 with lines title "control, dt* = 6.25e-5 (0-300 tau)"
