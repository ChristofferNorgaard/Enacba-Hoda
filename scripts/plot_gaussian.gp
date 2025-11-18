#!/usr/bin/gnuplot

# Output settings
set terminal pngcairo size 1200,900 enhanced font 'Verdana,12'
set output '../../figures/gaussian/gaussian_analysis.png'

# Layout
set multiplot layout 2,2 title "Gaussian FFT Analysis"

# Color scheme
set style line 1 lc rgb '#0060ad' lt 1 lw 2 pt 7 ps 0.5
set style line 2 lc rgb '#dd181f' lt 1 lw 2 pt 7 ps 0.5
set style line 3 lc rgb '#00a000' lt 1 lw 2 pt 7 ps 0.5
set style line 4 lc rgb '#9900cc' lt 1 lw 2 pt 7 ps 0.5

# Plot 1: Input signal
set title "Input Signal: Gaussian"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'gaussian_input.dat' using 1:2 with lines ls 1 notitle

# Plot 2: FFT Magnitude
set title "FFT Magnitude Spectrum"
set xlabel "Frequency"
set ylabel "|FFT|"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:2 with lines ls 2 notitle

# Plot 3: Real part
set title "Real Part"
set xlabel "Frequency"
set ylabel "Re(FFT)"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:3 with lines ls 3 notitle

# Plot 4: Imaginary part
set title "Imaginary Part"
set xlabel "Frequency"
set ylabel "Im(FFT)"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:4 with lines ls 4 notitle

unset multiplot

# Also create PDF version
set terminal pdfcairo size 12cm,9cm enhanced font 'Verdana,10'
set output '../../figures/gaussian/gaussian_analysis.pdf'
set multiplot layout 2,2 title "Gaussian FFT Analysis"

set title "Input Signal: Gaussian"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'gaussian_input.dat' using 1:2 with lines ls 1 notitle

set title "FFT Magnitude Spectrum"
set xlabel "Frequency"
set ylabel "|FFT|"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:2 with lines ls 2 notitle

set title "Real Part"
set xlabel "Frequency"
set ylabel "Re(FFT)"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:3 with lines ls 3 notitle

set title "Imaginary Part"
set xlabel "Frequency"
set ylabel "Im(FFT)"
set grid
set xrange [-50:50]
plot 'gaussian_fft.dat' using 1:4 with lines ls 4 notitle

unset multiplot

print "Saved figures to ../../figures/gaussian/"
