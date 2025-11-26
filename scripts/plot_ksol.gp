set terminal pdf size 14cm, 10cm
set output '../../figures/ksol/ksol.pdf'

# Set up 3D plot
set title "Toplotna enačba za različne vrednosti enačbe parametra k"
set xlabel "t [h]" font ",14"
set ylabel "k [1/h]" font ",14"
set zlabel "T [°C]" font ",14" rotate by 90

# Set ranges
set xrange [0:50]
set yrange [1:0]
set zrange [0:25]

# Grid and style
set grid
set hidden3d
set view 60, 45
set xyplane at 0
set pm3d
set style fill transparent solid 1

# Parameters
T_zun = 5.0  # ambient temperature
T_0 = 25.0   # initial temperature

# Define the cooling function
T(t, k) = T_zun + exp(-k*t) * (T_0 - T_zun)

# Color palette
set palette defined (0 "blue", 0.5 "#AA66DD", 1 "#FF6B8B")

# Plot with filled curves
splot for [i=0:20] '+' using 1:(i*0.05):(T($1, i*0.05)) with filledcurves lc palette z notitle
