#! /bin/bash
#adjust folder of patient (patxx, number of cases which starts with systole (for loop), name of the list(listxx.txt)) 

echo "running execute.sh..."
echo ""

PREFIX="$(dirname "$(pwd)")"
DATA_DIR=$PREFIX/data
INCL_DIR=$PREFIX/include

PATIENT_NAME=pat02_30fps
PATIENT_DIRECTORY_NAME=$PREFIX/uq/pat02/${PATIENT_NAME}/ 
INDEX_SYSTOLE_START=2
INDEX_SYSTOLE_END=13

for i in 0
  do :
  
  aprun -n 1 ./write $DATA_DIR/heartorg.h $DATA_DIR/heart.h ${PATIENT_DIRECTORY_NAME} ${INDEX_SYSTOLE_START} ${INDEX_SYSTOLE_END} ${PATIENT_NAME} submit.sh parameters 2018-3-290 0.0

  make clean all 

  mv $DATA_DIR/heart.h ${PATIENT_DIRECTORY_NAME}
  mv heartsolver ${PATIENT_DIRECTORY_NAME}
  mv submit.sh ${PATIENT_DIRECTORY_NAME}
  mv parameters ${PATIENT_DIRECTORY_NAME}

  done

echo "done."
echo ""
