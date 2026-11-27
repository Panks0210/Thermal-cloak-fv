#!/usr/bin/env bash
# Showcase: hide a copper insert in a carbon-steel plate.
#   background  carbon steel    k0 = 51.6 W/mK  -> 1   (normalised)
#   object      copper insert   kc = 398 / 51.6 = 7.71
#   laminate    Cu (398) / Ti-6Al-4V (6.7): contrast 59.4  -> sqrt(kCu kTi) = 51.6 = steel
# All models share R1 = 1, R2 = 2 on a 6 x 6 plate, hot left edge, cold right edge.
set -e
B=./build/tcloak; O=results/showcase; mkdir -p $O
n=${N_GRID:-800}; KC=7.71; C=59.4; M=$(python3 -c "import math;c=$C;print((1+c)/(2*math.sqrt(c)))")
$B --model reference                         --kc $KC --n $n --vtk --out $O/reference
$B --model bare                              --kc $KC --n $n --vtk --out $O/bare
$B --model ideal    --kmax 100               --kc $KC --n $n --vtk --out $O/ideal
$B --model shell    --m $M                   --kc $KC --n $n --vtk --out $O/shell
$B --model laminate --contrast $C --N 10     --kc $KC --n $n --vtk --out $O/laminate
$B --model laminate --contrast $C --N 10 --term plain --kc $KC --n $n --out $O/laminate_plain
$B --model ideal    --kmax 100 --scheme asym9 --kc $KC --n $n --out $O/ideal_asym9
