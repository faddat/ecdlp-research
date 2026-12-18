#!/bin/zsh
# usage: job.sh NJL L FIRST LAST  -> out/r_NJL_L_FIRST.txt ; cap 30 sqrt(r) additions (6 sqrt(r) for L=0)
cd "$(dirname "$0")"
cx=30; [[ $2 == 0 ]] && cx=6
CAPX=$cx ./rho9 instances.txt $3 $4 1 $1 $2 64 out/r_$1_$2_$3.txt
