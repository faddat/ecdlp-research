#!/bin/zsh
# usage: go.sh S   (S = jump coefficient bits, 0 = full)
cd "$(dirname "$0")"
: > res_$1.txt
./jc inst_all.txt 1020 2040 $1 64 10 64 res_$1.txt
./jc inst_all.txt 2040 3060 $1 64 12 64 res_$1.txt
echo done > fin_$1.flag
