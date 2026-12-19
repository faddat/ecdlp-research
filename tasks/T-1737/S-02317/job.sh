#!/bin/zsh
# usage: job.sh BITS NJL ARM -> out/r_BITS_NJL_ARM.txt (200 instances, 16 lockstep walkers)
cd "$(dirname "$0")"
b=$1; first=$((b*1000))
./rho30 inst_$b.txt $first $((first+200)) $2 $3 16 out/r_$1_$2_$3.txt
