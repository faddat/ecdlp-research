#!/bin/zsh
# usage: jobc.sh NJL FIRST LAST : negation walk, J=2^NJL, L=16, DB=10, random different jump escape, W=16, history CLEARED after every escape
cd "$(dirname "$0")"
CLEARH=1 DBO=10 ./rho13c instances.txt $2 $3 1 $1 16 16 out/cj$1_$2.txt
