#!/bin/zsh
# usage: job.sh BITS J ESC FIRST LAST  (G6 class walk var 1, DB=8, lag window 12, W=64, cap 30 sqrt(r))
cd "$(dirname "$0")"
DBO=8 LWIN=12 CAPX=30 ./rho60 instances$1.txt $4 $5 1 $2 $3 64 out/b$1_J$2_e$3_$4.txt
