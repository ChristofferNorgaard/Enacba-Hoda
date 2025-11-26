set terminal pdf size 14cm, 10cm
set output '../../figures/periodic/periodic.pdf'

# Set up 3D plot
set title "Toplotna enačba s sinusnim vsiljevanjem za različne vrednosti parametra A"
set key off
unset colorbox
set xlabel "t" font ",14"
set ylabel "A" font ",14"
set zlabel "T" font ",14" rotate by 90

# Set ranges
set xrange [0:100]
set yrange [1:10]
set zrange [-50:50]

# Grid and style
set grid
set view 60, 45
set xyplane at 0
set pm3d
set style fill transparent solid 0.5
# Color palette
set palette defined (0 "blue", 0.5 "#AA66DD", 1 "#FF6B8B")

# Plot data from file
# Format: A_value t T
splot for [i=10:1:-1] 'temperature_solutions.dat' using 1:(1.0 + (i-1)*1.0):(column(i+1)) with filledcurves notitle 
