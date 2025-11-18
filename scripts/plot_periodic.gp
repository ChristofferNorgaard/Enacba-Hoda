#!/usr/bin/gnuplot

set terminal pngcairo size 1200,800 enhanced font 'Verdana,12'
set output '../../figures/periodic/periodic_analysis.png'

set style line 1 lc rgb '#0060ad' lt 1 lw 2
set style line 2 lc rgb '#dd181f' lt 1 lw 2
set style line 3 lc rgb '#00a000' lt 1 lw 2

set multiplot layout 2,2 title "Periodic Signal Analysis"

set title "Input: Mixed Frequencies"
set xlabel "x"
set ylabel "Amplitude"
set grid
plot 'periodic_input.dat' using 1:2 with lines ls 1 notitle

set title "FFT Magnitude"
set xlabel "Frequency"
set ylabel "|FFT|"
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:2 with impulses lw 3 ls 2 notitle

set title "FFT Phase"
set xlabel "Frequency"
set ylabel "Phase (radians)"
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:(atan2($4,$3)) with points pt 7 ps 1 ls 3 notitle

set title "Power Spectrum (log scale)"
set xlabel "Frequency"
set ylabel "Power"
set logscale y
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:($2*$2) with impulses lw 3 ls 2 notitle

unset multiplot

set terminal pdfcairo size 12cm,8cm enhanced font 'Verdana,10'
set output '../../figures/periodic/periodic_analysis.pdf'

set multiplot layout 2,2 title "Periodic Signal Analysis"

set title "Input: Mixed Frequencies"
set xlabel "x"
set ylabel "Amplitude"
set grid
unset logscale y
plot 'periodic_input.dat' using 1:2 with lines ls 1 notitle

set title "FFT Magnitude"
set xlabel "Frequency"
set ylabel "|FFT|"
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:2 with impulses lw 3 ls 2 notitle

set title "FFT Phase"
set xlabel "Frequency"
set ylabel "Phase (radians)"
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:(atan2($4,$3)) with points pt 7 ps 1 ls 3 notitle

set title "Power Spectrum (log scale)"
set xlabel "Frequency"
set ylabel "Power"
set logscale y
set grid
set xrange [0:50]
plot 'periodic_fft.dat' using 1:($2*$2) with impulses lw 3 ls 2 notitle

unset multiplot

print "Saved figures to ../../figures/periodic/"
