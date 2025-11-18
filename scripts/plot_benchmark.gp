#!/usr/bin/gnuplot

# Output settings
set terminal pngcairo size 1200,800 enhanced font 'Verdana,12'
set output '../../figures/benchmark/benchmark_analysis.png'

# Color scheme
set style line 1 lc rgb '#dd181f' lt 1 lw 2 pt 7 ps 1.5
set style line 2 lc rgb '#0060ad' lt 1 lw 2 pt 9 ps 1.5
set style line 3 lc rgb '#00a000' lt 1 lw 2 pt 5 ps 1.5

# Layout
set multiplot layout 2,2 title "FFT vs DFT Benchmark"

# Plot 1: Timing comparison
set title "Execution Time Comparison"
set xlabel "N (problem size)"
set ylabel "Time (seconds)"
set logscale xy
set grid
set key top left
plot 'benchmark_dft_fft.dat' using 1:2 with linespoints ls 1 title "DFT", \
     '' using 1:3 with linespoints ls 2 title "FFT"

# Plot 2: Speedup
set title "Speedup Factor (DFT/FFT)"
set xlabel "N (problem size)"
set ylabel "Speedup"
set logscale x
unset logscale y
set grid
plot 'benchmark_dft_fft.dat' using 1:($2/$3) with linespoints ls 3 notitle

# Plot 3: Error
set title "Maximum Error |DFT - FFT|"
set xlabel "N (problem size)"
set ylabel "Max absolute error"
set logscale xy
set grid
set format y "10^{%T}"
plot 'benchmark_dft_fft.dat' using 1:5 with linespoints ls 1 notitle

# Plot 4: Theoretical scaling
set title "Complexity Comparison"
set xlabel "N (problem size)"
set ylabel "Normalized operations"
unset logscale y
set logscale xy
set grid
set key top left
plot 'benchmark_dft_fft.dat' using 1:($1*$1) with lines lw 2 dt 2 lc rgb '#dd181f' title "O(N^2) - DFT", \
     '' using 1:($1*log($1)/log(2)) with lines lw 2 dt 2 lc rgb '#0060ad' title "O(N log N) - FFT"

unset multiplot

# PDF version
set terminal pdfcairo size 12cm,8cm enhanced font 'Verdana,10'
set output '../../figures/benchmark/benchmark_analysis.pdf'

set multiplot layout 2,2 title "FFT vs DFT Benchmark"

set title "Execution Time Comparison"
set xlabel "N (problem size)"
set ylabel "Time (seconds)"
set logscale xy
set grid
set key top left
plot 'benchmark_dft_fft.dat' using 1:2 with linespoints ls 1 title "DFT", \
     '' using 1:3 with linespoints ls 2 title "FFT"

set title "Speedup Factor (DFT/FFT)"
set xlabel "N (problem size)"
set ylabel "Speedup"
set logscale x
unset logscale y
set grid
plot 'benchmark_dft_fft.dat' using 1:($2/$3) with linespoints ls 3 notitle

set title "Maximum Error |DFT - FFT|"
set xlabel "N (problem size)"
set ylabel "Max absolute error"
set logscale xy
set grid
set format y "10^{%T}"
plot 'benchmark_dft_fft.dat' using 1:5 with linespoints ls 1 notitle

set title "Complexity Comparison"
set xlabel "N (problem size)"
set ylabel "Normalized operations"
unset logscale y
set logscale xy
set grid
set key top left
plot 'benchmark_dft_fft.dat' using 1:($1*$1) with lines lw 2 dt 2 lc rgb '#dd181f' title "O(N^2) - DFT", \
     '' using 1:($1*log($1)/log(2)) with lines lw 2 dt 2 lc rgb '#0060ad' title "O(N log N) - FFT"

unset multiplot

print "Saved figures to ../../figures/benchmark/"
