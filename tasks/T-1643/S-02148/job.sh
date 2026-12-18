#!/bin/zsh
# usage: job.sh NJL FIRST LAST : negation walk (variant 1), J=2^NJL, window L=16, DB=10, random different jump escape, W=16
cd "$(dirname "$0")"
DBO=10 ./rho13 instances.txt $2 $3 1 $1 16 16 out/j$1_$2.txt
