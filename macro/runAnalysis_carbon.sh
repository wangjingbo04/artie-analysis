
# Liquid argon data

for i in `seq 21068 21079`;    
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "Carbon")'
done
    

