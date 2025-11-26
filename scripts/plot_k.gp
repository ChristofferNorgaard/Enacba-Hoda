# Gnuplot script to visualize ODE solver performance
# k vs Time with Maksimalna absolutna napak as color, for different numerical methods
set terminal pdf size 24cm, 14cm
set output '../../figures/k/k21.pdf'

set multiplot layout 2,3 title "Natančnost različnih metod (T_0 = 21)" font ",16"

# Set up color palette for error (log scale)
set palette defined (0 "blue", 1 "green", 2 "yellow", 3 "orange", 4 "red")
set cbrange [*:*]
set logscale cb
set format cb "10^{%T}"

# Add margins around the plot

# Euler
set title "Eulerjeva metoda"
set xlabel "k"
set ylabel "Računski čas (s)"
set logscale y
set format y "10^{%T}"
set grid
set cblabel "Maksimalna absolutna napak" rotate by 90

plot 'time_vs_error_T0_21.dat' using 1:2:3 with points pt 7 ps 0.5 lc palette z notitle

# Heun
set title "Heunova metoda"
plot 'time_vs_error_T0_21.dat' using 1:4:5 with points pt 7 ps 0.5 lc palette z notitle

# Midpoint
set title "Metoda srednje točke"
plot 'time_vs_error_T0_21.dat' using 1:6:7 with points pt 7 ps 0.5 lc palette z notitle

# RK4
set title "RK4"
set xlabel "k"
set ylabel "Računski čas (s)"
plot 'time_vs_error_T0_21.dat' using 1:8:9 with points pt 7 ps 0.5 lc palette z notitle

# PC4
set title "PC4"
plot 'time_vs_error_T0_21.dat' using 1:10:11 with points pt 7 ps 0.5 lc palette z notitle

# RKF
set title "RKF Method"
plot 'time_vs_error_T0_21.dat' using 1:12:13 with points pt 7 ps 0.5 lc palette z notitle

unset multiplot

# Same for T0 = -15
set output '../../figures/k/k-15.pdf'
set multiplot layout 2,3 title "Natančnost različnih metod (T_0 = -15)" font ",16"

set palette defined (0 "blue", 1 "green", 2 "yellow", 3 "orange", 4 "red")
set logscale cb
set logscale y
set format cb "10^{%T}"
set format y "10^{%T}"
# set offsets graph 0.01, graph 0.01, graph 0.01, graph 0.01

# Euler
set title "Eulerjeva metoda"
set xlabel "k"
set ylabel "Računski čas (s)"
set grid
set cblabel "Maksimalna absolutna napak" rotate by 90

plot 'time_vs_error_T0_-15.dat' using 1:2:3 with points pt 7 ps 0.5 lc palette z notitle

# Heun
set title "Heunova metoda"
plot 'time_vs_error_T0_-15.dat' using 1:4:5 with points pt 7 ps 0.5 lc palette z notitle

# Midpoint
set title "Metoda srednje točke"
plot 'time_vs_error_T0_-15.dat' using 1:6:7 with points pt 7 ps 0.5 lc palette z notitle

# RK4
set title "RK4"
set xlabel "k"
set ylabel "Računski čas (s)"
plot 'time_vs_error_T0_-15.dat' using 1:8:9 with points pt 7 ps 0.5 lc palette z notitle

# PC4
set title "PC4" 
plot 'time_vs_error_T0_-15.dat' using 1:10:11 with points pt 7 ps 0.5 lc palette z notitle

# RKF
set title "RKF"
plot 'time_vs_error_T0_-15.dat' using 1:12:13 with points pt 7 ps 0.5 lc palette z notitle

unset multiplot
