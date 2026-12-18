#!/bin/zsh
# usage: go.sh RULE MODE   (MODE A: dbits 8/10/12 for 36/40/44 bits; MODE B: dbits 6 for all sizes)
cd "$(dirname "$0")"
rule=$1; mode=$2
if [ "$mode" = A ]; then d1=8; d2=10; d3=12; else d1=6; d2=6; d3=6; fi
: > res_${rule}_$mode.txt
./jr instances.txt 0 1020 $rule 256 $d1 64 res_${rule}_$mode.txt
./jr instances.txt 1020 2040 $rule 256 $d2 64 res_${rule}_$mode.txt
./jr instances.txt 2040 3060 $rule 256 $d3 64 res_${rule}_$mode.txt
echo done > fin_${rule}_$mode.flag
