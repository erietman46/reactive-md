# e_E(t) of every task 7 test, one line per time step (from analyse.py):
#     gnuplot -e "root='/scratch/$USER/no2-runs/task07-nve-validation'" plot.gp
# writes <root>/energy/<test>.png. The columns of <test>.dat: t_tau, then
# e_E for dt* = 0.005, 0.0025, ... (largest first; NaN after a blow-up).
steps = "0.005 0.0025 0.001 0.0005 0.00025 0.000125 0.0000625"
set terminal png size 1000,650
set xlabel "t / tau"
set ylabel "e_E = (E(t) - E(0)) / (N epsilon)"
set key outside right
set grid
do for [test in "free pair dimer encounter small dense"] {
    set output sprintf("%s/energy/%s.png", root, test)
    set title sprintf("task 7, %s", test)
    plot for [i = 1:words(steps)] sprintf("%s/energy/%s.dat", root, test) \
        using 1:(column(i + 1)) with lines title sprintf("dt* = %s", word(steps, i))
}
