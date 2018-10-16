#! /bin/bash
#adjust folder of patient (patxx, number of cases which starts with systole (for loop), name of the list(listxx.txt)) 

echo "running execute.sh..."
echo ""

PREFIX="$(dirname "$(pwd)")"
DATA_DIR=$PREFIX/data
INCL_DIR=$PREFIX/include

c=0 
#
for line in $(cat $DATA_DIR/listclinical.txt) 
do
    myArray[$c]="$line" # store line
    c=$(($c + 1)) # increase counter by 1
done

j=0
k=0
m=0
l=0

d=$((($c-3)/4))
echo $c $d

for i in {0..0} #listed in listclinical to be simulated
do :
   k=$(($l + 1))
   m=$(($l + 2)) 

   aprun -n 1 ./write $DATA_DIR/heartorg.h $DATA_DIR/heart.h $PREFIX/uq/pat02/${myArray[$l]}/ ${myArray[$k]} ${myArray[$m]} ${myArray[$l]} submit.sh $DATA_DIR/parameters 2018-3-296 0.0

   make clean all

   mv $DATA_DIR/heart.h $PREFIX/uq/pat02/${myArray[$l]}
   mv heart $PREFIX/uq/pat02/${myArray[$l]}
   mv submit.sh $PREFIX/uq/pat02/${myArray[$l]}
   mv parameters $PREFIX/uq/pat02/${myArray[$l]}
   
   l=$(($l + 3))
    
done

echo "done."
echo ""
