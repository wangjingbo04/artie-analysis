
# Liquid argon data

for i in `seq 20831 20854`;    
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "LAr")'
done
    

for i in `seq 20993 20997`;   
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "LAr")'
done

for i in `seq 21004 21006`;   
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "LAr")'
done

# Gaseous argon data

for i in `seq 21014 21022`;
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "GAr")'
done

for i in `seq 21081 21089`;
do  
    echo Processing Run: $i;
    root -b -q -l 'Loop.C('${i}', "GAr")'
done
