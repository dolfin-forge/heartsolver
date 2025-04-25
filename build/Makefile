PREFIX = $(shell dirname "$(shell pwd)")

# Convenience variables for local installation
INCL_DIR = $(PREFIX)/include
SRC_DIR = $(PREFIX)/src
OBJ_DIR = $(PREFIX)/obj
DATA_DIR = $(PREFIX)/data

# Compiler flags
#CFLAGS  = `pkg-config --cflags dolfin` `pkg-config --cflags ufc-1` -I$(INCL_DIR)/ -I$(DATA_DIR)/ -g  
CFLAGS  = `pkg-config --cflags dolfin` `pkg-config --cflags ufc-1` -I$(INCL_DIR)/ -I$(DATA_DIR)/ 
LIBS    = `pkg-config --libs dolfin` `pkg-config --libs petsc`
CXX     = `pkg-config --variable=compiler dolfin`

# Patient specific parameters for local installation
PATIENT_NAME=temp2
PATIENT_DIRECTORY=/cfs/klemming/projects/snic/heartsolver/enblad/${PATIENT_NAME}

TARGET  = heartsolver

SRC = $(wildcard $(SRC_DIR)/*.cpp) 
OBJS = $(SRC:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o) 

all: $(TARGET)

$(TARGET): $(OBJS) 
	$(CXX) $(CFLAGS) $(PREFIX)/main.cpp $(OBJS) $(LIBS) -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CXX) $(CFLAGS) -c $< -o $@

# Compile patient specific data
dataprepare:	
 
# Installation in patient specific folder
install:
	cp ${DATA_DIR}/heart.h ${PATIENT_DIRECTORY}
	mv heartsolver ${PATIENT_DIRECTORY}
	cp submit.sh ${PATIENT_DIRECTORY}
	cp parameters ${PATIENT_DIRECTORY}
	cp post.sh ${PATIENT_DIRECTORY}

# Reinstallation in patient specific folder
reinstall:
	rm ${PATIENT_DIRECTORY}/heartsolver
	cp ${DATA_DIR}/heart.h ${PATIENT_DIRECTORY}
	mv heartsolver ${PATIENT_DIRECTORY}
	cp submit.sh ${PATIENT_DIRECTORY}
	cp parameters ${PATIENT_DIRECTORY}
	cp post.sh ${PATIENT_DIRECTORY}

# Run the heartsolver
run:
	(cd ${PATIENT_DIRECTORY} && sbatch submit.sh)	

clean: patientdirectoryclean solverclean

solverclean: 
	-rm -f *.o core *.core main.o write *.e log $(OBJS) $(TARGET)  

patientdirectoryclean:
	-rm -f ${PATIENT_DIRECTORY}/* 

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin

.PHONY:	testa
