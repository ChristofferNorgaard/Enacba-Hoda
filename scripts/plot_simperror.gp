set terminal pdf size 14cm, 10cm
set output '../../figures/simperror/errorT0.pdf'

# Prvi graf - Signal z avtokorelacijo
set xlabel "Korak h"
set ylabel "Maksimalna absolutna napaka"
set logscale x
set logscale y
set xrange [*:*] reverse
set title "Napaka različnih metod za T(0) = 21"
set grid
set key top right

f(x) = x/10
g(x) = (x**2)/100
h(x) = (x**4)/10000

plot 'error_vs_h.dat' using 1:2 with lp lw 1.5 title "Euler",\
     'error_vs_h.dat' using 1:3 with lp lw 3 title "Heun",\
     'error_vs_h.dat' using 1:4 with lp lw 1.5 title "Midpoint",\
     'error_vs_h.dat' using 1:5 with lp lw 1.5 title "RK4",\
     'error_vs_h.dat' using 1:6 with lp lw 1.5 title "PC4", \
     f(x) dt 2 title "1. red", \
     g(x) dt 2 title "2. red", \
     h(x) dt 2 title "4. red" 

set output '../../figures/simperror/errorT1.pdf'
set title "Napaka različnih metod za T(0) = -15"

plot 'error_vs_h.dat' using 1:7 with lp lw 1.5 title "Euler",\
     'error_vs_h.dat' using 1:8 with lp lw 3 title "Heun",\
     'error_vs_h.dat' using 1:9 with lp lw 1.5 title "Midpoint",\
     'error_vs_h.dat' using 1:10 with lp lw 1.5 title "RK4",\
     'error_vs_h.dat' using 1:11 with lp lw 1.5 title "PC4",\
     f(x) dt 2 title "1. red", \
     g(x) dt 2 title "2. red", \
     h(x) dt 2 title "4. red" 
