#!/bin/zsh
# usage: job.sh M FIRST LAST : multi-target DP rho, m targets (first m of each session), shared DP table, W=64, J=256, DB = round(log2(sqrt(r)/3200)), cap 40*2^DB steps
cd "$(dirname "$0")"
CAPX=400 ./rho17 sessions.txt $2 $3 $1 64 out/m$1_$2.txt
