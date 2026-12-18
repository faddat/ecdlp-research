#!/bin/sh
# cc -O2 -o rho11 rho11.c -lm first.
# rho11 args: inst_file first_idx last_idx variant(1=class) NJL(6=>J=64) RULE W=64 outfile.
for r in 1 2 3 4; do
  LWIN=4 CAPX=12.2474 ./rho11 inst_all44.txt 200 400 1 6 "$r" 64 "out_$r.txt" &
done
wait
