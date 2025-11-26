set terminal pdf size 14cm, 10cm
set output '../../figures/speed/speedT0.pdf'

# Prvi graf - Signal z avtokorelacijo
set xlabel "s"
set ylabel "Maksimalna absolutna napaka"
set logscale x
set logscale y
set title "Napaka različnih metod za T(0) = 21"
set grid
set key top right
set format x "10^{%T}"
set format y "10^{%T}"

plot 'time_vs_error_T0_21.dat' using 1:2 with lp lw 1.5 title "Euler",\
     'time_vs_error_T0_21.dat' using 3:4 with lp lw 3 title "Heun",\
     'time_vs_error_T0_21.dat' using 5:6 with lp lw 1.5 title "Midpoint",\
     'time_vs_error_T0_21.dat' using 7:8 with lp lw 1.5 title "RK4",\
     'time_vs_error_T0_21.dat' using 9:10 with lp lw 1.5 title "PC4", \
     'time_vs_error_T0_21.dat' using 11:12 with lp lw 1.5 title "RKF"


set output '../../figures/speed/speedT1.pdf'

set title "Napaka različnih metod za T(0) = -15"
plot 'time_vs_error_T0_-15.dat' using 1:2 with lp lw 1.5 title "Euler",\
     'time_vs_error_T0_-15.dat' using 3:4 with lp lw 3 title "Heun",\
     'time_vs_error_T0_-15.dat' using 5:6 with lp lw 1.5 title "Midpoint",\
     'time_vs_error_T0_-15.dat' using 7:8 with lp lw 1.5 title "RK4",\
     'time_vs_error_T0_-15.dat' using 9:10 with lp lw 1.5 title "PC4", \
     'time_vs_error_T0_-15.dat' using 11:12 with lp lw 1.5 title "RKF"


