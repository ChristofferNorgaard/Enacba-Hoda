#!/usr/bin/gnuplot
load '../../scripts/magma.pal'
set terminal pdf size 20cm, 10cm
set output '../../figures/owls_auto/spectrograms.pdf'

set multiplot layout 1,2

# Color palette (hot colormap: purple -> red -> orange -> yellow)
# set palette defined (0 "purple", 1 "red", 2 "orange", 3 "yellow")

# Common settings
set pm3d map
set pm3d interpolate 2,2
unset key

# Left plot - Sova 1
set title "SOVA (autokorelirana)" font 'Arial,16'
set xlabel "t [s]" font 'Arial,14'
set ylabel "Frekvenca [Hz]" font 'Arial,14'
set xrange [0:2.2]
set yrange [0:5000]
set cbrange [-80:0]
unset colorbox

splot 'spectrogram1.dat' using 1:2:3 with pm3d

# Right plot - Sova 2
set title "CIA (autokorelirana)" font 'Arial,16'
set xlabel "t [s]" font 'Arial,14'
set ylabel "Frekvenca [Hz]" font 'Arial,14'
set xrange [0:2.2]
set yrange [0:5000]
set cbrange [-80:0]
unset colorbox

splot 'spectrogram2.dat' using 1:2:3 with pm3d

unset multiplot
