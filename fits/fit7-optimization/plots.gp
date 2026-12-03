set terminal pngcairo size 1000,700
set xlabel 'R/sigma'
set xrange [0.45:2]
set grid
set output 'radial_pmf.png'
set ylabel 'F/epsilon'
set yrange [-40:20]
plot 'radial_pmf.dat' u 1:3 w l lw 2 title 'Radial PMF'
set output 'radial_pmf_full.png'
set autoscale y
plot 'radial_pmf.dat' u 1:($1>=0.60 && $1<=2 ? $3 : 1/0) w l lw 2 title 'Radial PMF'
set yrange [1e-3:*]
set output 'radial_g.png'
set ylabel 'g(R)'
set logscale y
plot 'radial_pmf.dat' u 1:2 w l lw 2 title 'Orientational average'
