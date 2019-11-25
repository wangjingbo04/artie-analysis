#!/bin/bash

#PATHTODATA=caen2018
PATHTODATA=../artiedata/
PATHTOBIN=stage0_bin

for i in `seq 20829 21051`;

do
    echo Processing Run: $i;
   ./DANCE_Analysis $PATHTODATA $i stage0_caen2018.cfg;

done
