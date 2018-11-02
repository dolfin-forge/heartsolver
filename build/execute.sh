#! /bin/bash

echo "running execute.sh..."
echo ""

PREFIX="$(dirname "$(pwd)")"
DATA_DIR=$PREFIX/data
INCL_DIR=$PREFIX/include

# Patient specific parameters for local installation of the heartsolver
PATIENT_NAME=pat02_30fps
PATIENT_DIRECTORY_NAME=$PREFIX/uq/pat02/${PATIENT_NAME}/ 
INDEX_SYSTOLE_START=2
INDEX_SYSTOLE_END=13

# Compile patient specific files  
aprun -n 1 ./write $DATA_DIR/heartorg.h $DATA_DIR/heart.h \
${PATIENT_DIRECTORY_NAME} ${INDEX_SYSTOLE_START} ${INDEX_SYSTOLE_END} \
${PATIENT_NAME} submit.sh parameters 2018-3-296 0.0

# Compile the heartsolver
make clean all

# Local installation in patient specific folder
mv $DATA_DIR/heart.h ${PATIENT_DIRECTORY_NAME}
mv heartsolver ${PATIENT_DIRECTORY_NAME}
mv submit.sh ${PATIENT_DIRECTORY_NAME}
mv parameters ${PATIENT_DIRECTORY_NAME}

echo "done"

