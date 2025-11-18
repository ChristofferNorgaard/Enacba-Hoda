#!/usr/bin/gnuplot

# Output settings
set terminal pngcairo size 1400,1000 enhanced font 'Verdana,12'
set output '../../figures/correlation/correlation_analysis.png'

# Color scheme
set style line 1 lc rgb '#0060ad' lt 1 lw 2
set style line 2 lc rgb '#dd181f' lt 1 lw 2
set style line 3 lc rgb '#00a000' lt 1 lw 2
set style line 4 lc rgb '#9900cc' lt 1 lw 2
set style line 5 lc rgb '#ff8800' lt 1 lw 2

# Layout
set multiplot layout 2,3 title "Correlation Analysis"

# Plot 1: Signal 1
set title "Signal 1: Gaussian at x=-1"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'signal1.dat' using 1:2 with lines ls 1 notitle

# Plot 2: Signal 2
set title "Signal 2: Gaussian at x=1.5"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'signal2.dat' using 1:2 with lines ls 2 notitle

# Plot 3: Cross-correlation
set title "Cross-correlation"
set xlabel "Lag"
set ylabel "Correlation"
set grid
plot 'crosscorr_gaussians.dat' using 1:2 with lines ls 3 notitle

# Plot 4: Autocorrelation of Gaussian
set title "Autocorrelation: Gaussian"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
plot 'autocorr_gaussian.dat' using 1:2 with lines ls 4 notitle

# Plot 5: Autocorrelation of periodic signal
set title "Autocorrelation: Periodic Signal"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
plot 'autocorr_periodic.dat' using 1:2 with lines ls 5 notitle

# Plot 6: Zoom on autocorrelation
set title "Autocorrelation: Periodic (zoomed)"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
set xrange [0:100]
plot 'autocorr_periodic.dat' using 1:2 with lines ls 5 notitle

unset multiplot

# PDF version
set terminal pdfcairo size 14cm,10cm enhanced font 'Verdana,10'
set output '../../figures/correlation/correlation_analysis.pdf'

set multiplot layout 2,3 title "Correlation Analysis"

set title "Signal 1: Gaussian at x=-1"
set xlabel "x"
set ylabel "Amplitude"
set grid
set autoscale x
plot 'signal1.dat' using 1:2 with lines ls 1 notitle

set title "Signal 2: Gaussian at x=1.5"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'signal2.dat' using 1:2 with lines ls 2 notitle

set title "Cross-correlation"
set xlabel "Lag"
set ylabel "Correlation"
set grid
plot 'crosscorr_gaussians.dat' using 1:2 with lines ls 3 notitle

set title "Autocorrelation: Gaussian"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
plot 'autocorr_gaussian.dat' using 1:2 with lines ls 4 notitle

set title "Autocorrelation: Periodic Signal"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
plot 'autocorr_periodic.dat' using 1:2 with lines ls 5 notitle

set title "Autocorrelation: Periodic (zoomed)"
set xlabel "Lag"
set ylabel "Autocorrelation"
set grid
set xrange [0:100]
plot 'autocorr_periodic.dat' using 1:2 with lines ls 5 notitle

unset multiplot

print "Saved figures to ../../figures/correlation/"
