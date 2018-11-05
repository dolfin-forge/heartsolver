# Compiler flags
CFLAGS  = `pkg-config --cflags dolfin` `pkg-config --cflags ufc-1` -I$(INCL_DIR)/ -I$(DATA_DIR)/ -g  
LIBS    = `pkg-config --libs dolfin`
CXX     = `pkg-config --variable=compiler dolfin`

PREFIX = $(shell dirname "$(shell pwd)")

# Convenience variables for local installation
INCL_DIR = $(PREFIX)/include
SRC_DIR = $(PREFIX)/src
OBJ_DIR = $(PREFIX)/obj
DATA_DIR = $(PREFIX)/data

# Patient specific parameters for for local installation
PATIENT_NAME=30fps
PATIENT_DIRECTORY=${PREFIX}/uq/pat02/${PATIENT_NAME}
INDEX_SYSTOLE_START=2
INDEX_SYSTOLE_END=13

TARGET  = heartsolver

SRC = $(wildcard $(SRC_DIR)/*.cpp) 
OBJS = $(SRC:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o) 

all: dataprepare $(TARGET)

$(TARGET): $(OBJS) 
	$(CXX) $(CFLAGS) $(PREFIX)/main.cpp $(OBJS) $(LIBS) -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CXX) $(CFLAGS) -c $< -o $@

# Compile patient specific data
dataprepare: clean	
	$(CXX) $(CFLAGS) WriteFile.cpp $(LIBS) -o write

	aprun -n 1 ./write ${DATA_DIR}/heartorg.h ${DATA_DIR}/heart.h ${PATIENT_DIRECTORY} ${INDEX_SYSTOLE_START} ${INDEX_SYSTOLE_END} ${PATIENT_NAME}

# Installation in patient specific folder
install:
	mv ${DATA_DIR}/heart.h ${PATIENT_DIRECTORY}
	mv heartsolver ${PATIENT_DIRECTORY}
	cp submit.sh ${PATIENT_DIRECTORY}
	cp parameters ${PATIENT_DIRECTORY}

# Run the heartsolver
run:
	(cd ${PATIENT_DIRECTORY} && sbatch submit.sh)	

clean: patientdirectoryclean
	-rm -f *.o core *.core main.o write *.e log ../Makefile $(OBJS) $(TARGET)  

patientdirectoryclean:
	-rm -f ${PATIENT_DIRECTORY}/*

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin

.PHONY:	testa
