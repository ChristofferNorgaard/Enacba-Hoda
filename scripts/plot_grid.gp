#!/usr/bin/gnuplot

# Set terminal and output
set terminal pngcairo size 1600,800 enhanced font 'Verdana,12'
set output 'power_line_analysis.png'

# Overall layout - 1x2 for 50Hz and 60Hz
set multiplot layout 1,2 title "Analiza frekvenc električnega omrežja (50 Hz & 60 Hz)" font ",16"

# Style settings
set grid
set style line 1 lc rgb '#0060ad' lt 1 lw 2
set style line 2 lc rgb '#dd181f' lt 1 lw 2

# Plot 1: 50 Hz region
set title "50 Hz območje"
set xlabel "Frekvenca (Hz)"
set ylabel "Moč (dB)"
set xrange [48:52]
set key top right

plot 'signal_fft.dat' using 1:4 with lines lw 2 lc rgb '#0060ad' title 'Signal', \
     'autocorr_fft.dat' using 1:4 with lines lw 2 lc rgb '#dd181f' title 'Autocorr'

# Plot 2: 60 Hz region
set title "60 Hz območje"
set xlabel "Frekvenca (Hz)"
set ylabel "Moč (dB)"
set xrange [58:62]

plot 'signal_fft.dat' using 1:4 with lines lw 2 lc rgb '#0060ad' title 'Signal', \
     'autocorr_fft.dat' using 1:4 with lines lw 2 lc rgb '#dd181f' title 'Autocorr'

unset multiplot

# Combined view of both regions
set output 'power_line_combined.png'
set terminal pngcairo size 1200,800 enhanced font 'Verdana,12'

set title "Moč Line Frequencies: 50-60 Hz Range"
set xlabel "Frekvenca (Hz)"
set ylabel "Moč (dB)"
set xrange [45:65]
set grid
set key top right

plot 'signal_fft.dat' using 1:4 with lines lw 3 lc rgb '#0060ad' title 'Signal Spectrum', \
     'autocorr_fft.dat' using 1:4 with lines lw 2 lc rgb '#dd181f' title 'Autocorrelation Spectrum'

# Autocorrelation plot (subsampled, so fast)
set output 'autocorrelation_subsampled.png'

set title "Autocorrelation Function (Subsampled)"
set xlabel "Lag (samples)"
set ylabel "Autocorrelation"
set autoscale
unset xrange

plot 'autocorrelation.dat' using 1:3 with lines lw 2 lc rgb '#0060ad' notitle

print ""
print "=============================================="
print "Plots generated (optimized for large files):"
print "  - power_line_analysis.png (50 & 60 Hz)"
print "  - power_line_combined.png (45-65 Hz)"
print "  - autocorrelation_subsampled.png"
print "=============================================="
print ""
print "Only 50-60 Hz frequency range plotted for speed!"
print ""
