#!/bin/bash

#PATHTODATA=caen2018
PATHTODATA=../
PATHTOBIN=stage0_bin

for i in `seq 20852 21058`;

do
    echo Processing Run: $i;
   ./DANCE_Analysis $PATHTODATA $i stage0_caen2018.cfg;
   ./DANCE_Analysis $PATHTOBIN $i stage1_dicer.cfg;

done
