#!/bin/zsh
# usage: job.sh VAR(1=order-6 A=6, 2=negation A=2) UNITAG(0=canonical rescaling each step,1=unit-agnostic) FIRST LAST ; J=64, DB=6, random-different escape, W=64 walkers, lags 2-4, cap 60 sqrt(r)
cd "$(dirname "$0")"
UNITAG=$2 DBO=6 LWIN=4 CAPX=60 ./rho80 instances44.txt $3 $4 $1 64 1 64 out/v$1_u$2_$3.txt
