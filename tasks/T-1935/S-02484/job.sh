#!/bin/zsh
# usage: job.sh BITS VAR J ESC FIRST LAST  (VAR 1 = G6 class walk, 2 = negation walk; DB=10, lag window 12, W=64, cap 30 sqrt(r))
cd "$(dirname "$0")"
DBO=10 LWIN=12 CAPX=30 ./rho60 instances$1.txt $5 $6 $2 $3 $4 64 out/b$1_v$2_J$3_e$4_$5.txt
