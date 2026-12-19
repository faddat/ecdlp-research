#!/bin/zsh
# usage: job.sh CURVE DB TMODE NSESS -> res/r_CURVE_DB_TMODE.txt
cd "$(dirname "$0")"
./rho50 curves.txt $1 $4 $2 $3 res/r_$1_$2_$3.txt 1796
