#!/usr/bin/env bash
# Transient (implicit Euler) runs for the animation. Volumetric heat capacity, normalised by steel
# (7850 kg/m3 x 460 J/kgK): rc = background, core(Cu), A(Cu), B(Ti-6Al-4V)
set -e
B=./build/tcloak; O=results/transient; mkdir -p $O
COMMON="--kc 7.71 --n 400 --dt 0.04 --steps 400 --every 5 --rc 1,0.955,0.955,0.65"
$B --model reference                    $COMMON --out $O/reference
$B --model bare                         $COMMON --out $O/bare
$B --model laminate --contrast 59.4 --N 10 $COMMON --out $O/laminate
