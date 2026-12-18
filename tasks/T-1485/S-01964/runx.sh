#!/bin/sh
# usage: runx.sh NJL ESC TAG ranges...   (half-open index ranges a-b)
NJL=$1; ESC=$2; TAG=$3; shift 3
for rg in "$@"; do a=${rg%-*}; b=${rg#*-}; s=$a; while [ $s -lt $b ]; do e=$((s+10)); [ $e -gt $b ] && e=$b; echo "$s $e"; s=$e; done; done | CAPX=100 xargs -P 9 -L 1 sh -c './rho3 instances.txt $0 $1 2 '$NJL' '$ESC' 64 results/res_'$TAG'_$0.txt'
