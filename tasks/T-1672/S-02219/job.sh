#!/bin/zsh
# usage: job.sh NJL DB FIRST LAST : negation walk (variant 1), J=2^NJL, window L=12, random different jump escape, W=16, DB given
cd "$(dirname "$0")"
DBO=$2 ./rho13 instances.txt $3 $4 1 $1 12 16 out/n_J$1_DB$2_$3.txt
