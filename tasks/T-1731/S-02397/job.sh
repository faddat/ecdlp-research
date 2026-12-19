#!/bin/zsh
# usage: job.sh ARM FIRST LAST ; negation-map walk 48 bits, W=16, lags 2-4, cap 30 sqrt(r)
#  arms: R8 (J=256,DB=12,x=8) R16a (J=256,DB=13,x=16) R16b (J=128,DB=12,x=16) R32 (J=256,DB=14,x=32)  random-different escape
#        D8 D16a D16b D32 : same cells with deterministic index+1 escape (point-functional control)
cd "$(dirname "$0")"
case $1 in
 R8) NJL=8;DB=12;E=0;; R16a) NJL=8;DB=13;E=0;; R16b) NJL=7;DB=12;E=0;; R32) NJL=8;DB=14;E=0;;
 D8) NJL=8;DB=12;E=1;; D16a) NJL=8;DB=13;E=1;; D16b) NJL=7;DB=12;E=1;; D32) NJL=8;DB=14;E=1;;
esac
MODE=0 DBF=$DB ESCR=$E CAPX=30 ./rho40 inst48.txt $2 $3 1 $NJL 4 16 res/r_$1_$2.txt
