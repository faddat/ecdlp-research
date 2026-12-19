#!/bin/zsh
# usage: job.sh CURVE S0 S1 -> res/r_CURVE_S0.txt ; DB=10, J in {16,64,256,1024}, m in {1,2,4,8,16}, escape 0=random different 1=index+1
cd "$(dirname "$0")"
./rho70 curves.txt $1 $2 $3 10 res/r_$1_$2.txt 1831
