set terminal pdf size 14cm, 10cm
set output '../../figures/autocorrelation/auto_example.pdf'

set title "Analiza signala in avtokorelacija" font "Arial,14"

# Prvi graf - Signal z avtokorelacijo
set xlabel "Pozicija x / Zamik"
set ylabel "Amplituda"
set title "Signal (kosinus + beli šum) in avtokorelacijska funkcija"
set grid
set key top right

plot 'signal.dat' using 1:2 with lines lw 1.5 lc rgb "blue" title "Signal", \
     'autocorrelation.dat' using 1:2 with lines lw 1.5 lc rgb "red" title "Avtokorelacija", \

unset multiplot
