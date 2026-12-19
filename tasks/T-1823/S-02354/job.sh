#!/bin/zsh
# usage: job.sh ARM DB FIRST LAST ; negation-map walk (variant 1), 44-bit certified j=0 curves, W=16 walkers, cycle window lags 2-4, J=2^NJL, DB, cap 30 sqrt(r) additions
#  I    : cycle-triggered escape, deterministic index+1, J=256
#  P512 : cycle escape (random different) + periodic break every T=512=A*J trail steps, J=256
#  P1024: as P512 with T=1024=2*A*J
#  Z16  : cycle escape (random different), J=65536 (base cost, x<=0.125)
cd "$(dirname "$0")"
case $1 in
 I) NJL=8; ESCR=1; MODE=0; BRK=512;;
 P512) NJL=8; ESCR=0; MODE=2; BRK=512;;
 P1024) NJL=8; ESCR=0; MODE=2; BRK=1024;;
 Z16) NJL=16; ESCR=0; MODE=0; BRK=512;;
esac
MODE=$MODE BRK=$BRK DBF=$2 ESCR=$ESCR CAPX=30 ./rho40 inst44.txt $3 $4 1 $NJL 4 16 res/r_$1_$2_$3.txt
