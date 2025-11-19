set terminal pdf size 14cm, 10cm
set output '../../figures/alpha/alpha.pdf'

set title "Analiza signala in avtokorelacija" font "Arial,14"

# Prvi graf - Signal z avtokorelacijo
set xlabel "Pozicija x / Zamik"
set ylabel "Amplituda"
set title "Signal (kosinus + beli šum) in avtokorelacijska funkcija"
set grid
set key top right
set xrange [0: 18]
set yrange [-2:2]

plot 'alphas.dat' using 1:2 with lines lw 1.5 lc rgb "blue" title "alpha=0.1", \
     'alphas.dat' using 1:3 with lines lw 1.5 lc rgb "red" title "alpha=1", \
     'alphas.dat' using 1:4 with lines lw 1.5 lc rgb "green" title "alpha=2", \
     'alphas.dat' using 1:5 with lines lw 1.5 lc rgb "yellow" title "alpha=5", \

unset multiplot
