#!/bin/zsh
# usage: job.sh BITS VAR(0=plain A=1,2=negation A=2,1=order-6 A=6) W DB FIRST LAST ; J=256, class-functional escape (index+1, ESC=2), lags 2-4, cap 30 sqrt(r)
cd "$(dirname "$0")"
UNITAG=0 DBO=$4 LWIN=4 CAPX=30 ./rho80 instances$1.txt $5 $6 $2 256 2 $3 out/b$1_v$2_w$3_d$4_$5.txt
