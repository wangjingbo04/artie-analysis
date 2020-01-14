    
for i in `seq 20831 20854`;
    
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "data")'
done

for i in `seq 20868 20882`;

do
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "data")'
done

