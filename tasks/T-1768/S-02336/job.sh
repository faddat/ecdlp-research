#!/bin/zsh
# usage: job.sh ARM DB FIRST LAST
# G  : cycle-triggered escape only (lags 2-4, random different jump), J=256        (x = 2^DB/512 from cycles)
# B  : cycle escape + Bernoulli break, probability 1/512 per step, J=4096          (x_design = 2^DB/512)
# D  : cycle escape + periodic break every T trail steps, J=4096, T matched so that the mean number of breaks per trail equals x_design: T = round(2^DB * ln(1+512/2^DB))
# D0 : as D with the nominal T = 512
# Z  : cycle escape only, J=4096 (no extra breaks)
cd "$(dirname "$0")"
case $2 in 10) TD=415;; 12) TD=482;; 14) TD=505;; esac
case $1 in
 G) M=0; NJL=8; BR=512;; B) M=1; NJL=12; BR=512;; D) M=2; NJL=12; BR=$TD;; D0) M=2; NJL=12; BR=512;; Z) M=3; NJL=12; BR=512;;
esac
MODE=$M BRK=$BR DBF=$2 ESCR=0 CAPX=30 ./rho40 inst44.txt $3 $4 1 $NJL 4 16 res/r_$1_$2_$3.txt
