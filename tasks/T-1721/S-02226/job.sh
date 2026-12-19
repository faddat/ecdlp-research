#!/bin/zsh
# usage: job.sh ARM(0 kept,1 cleared,2 suspend) NJL FIRST LAST : negation walk (variant 1), J=2^NJL, window L=16, DB=10, random different jump escape, W=16
cd "$(dirname "$0")"
case $1 in 0) CL=0;SU=0;; 1) CL=1;SU=0;; 2) CL=0;SU=1;; esac
CLEARH=$CL SUSP=$SU DBO=10 ./rho13 instances.txt $3 $4 1 $2 16 16 out/a$1_J$2_$3.txt
