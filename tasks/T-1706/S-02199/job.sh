#!/bin/zsh
# usage: job.sh VAR(0 plain,1 order-4 class,2 negation) J ESC(1 random different jump,2 index+1) FIRST LAST ; DB = 10, lags 2-4, W = 64, global cap 30 sqrt(r) additions
cd "$(dirname "$0")"
DBO=10 LWIN=4 CAPX=30 ./rho19 instances.txt $4 $5 $1 $2 $3 64 out/v$1_J$2_e$3_$4.txt
