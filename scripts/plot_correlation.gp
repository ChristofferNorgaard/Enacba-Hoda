#!/usr/bin/gnuplot

# Set terminal and output
set terminal pdf size 24cm, 20cm
set output '../../figures/correlation/corr.pdf'

# Overall layout
set multiplot layout 2,2 title "Korelacija različnih posnetkov sov" font ",16"

# Style settings
set grid
set style line 1 lc rgb '#0060ad' lt 1 lw 2  # Blue for Reference 1
set style line 2 lc rgb '#dd181f' lt 1 lw 2  # Red for Reference 2

# Plot 1: Test File 1
set title "Velika uharica s črički"
set xlabel "Zamik"
set ylabel "Korelacija"
set key top right
plot 'mix1.dat' using 1:2 with lines ls 1 title 'SOVA', \
     'mix1.dat' using 1:3 with lines ls 2 title 'CIA'

# Plot 2: Test File 2
set title "Velika uharica s črički ob potoku"
set xlabel "Zamik"
set ylabel "Korelacija"
set key top right
plot 'mix2.dat' using 1:2 with lines ls 1 title 'SOVA', \
     'mix2.dat' using 1:3 with lines ls 2 title 'CIA'

# Plot 3: Test File 3
set title "Velika uharica s črički ob deroči reki"
set xlabel "Zamik"
set ylabel "Korelacija"
set key top right
plot 'mix3.dat' using 1:2 with lines ls 1 title 'SOVA', \
     'mix3.dat' using 1:3 with lines ls 2 title 'CIA'

# Plot 4: Test File 4
set title "Velika uharica 2 ob deroči reki"
set xlabel "Zamik"
set ylabel "Korelacija"
set key top right
plot 'mix4.dat' using 1:3 with lines ls 2 title 'CIA', \
     'mix4.dat' using 1:2 with lines ls 1 title 'SOVA'

unset multiplot
