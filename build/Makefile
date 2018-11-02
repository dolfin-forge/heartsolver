# Compiler variables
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
PATIENT_NAME=pat02_30fps
PATIENT_DIRECTORY_NAME=${PREFIX}/uq/pat02/${PATIENT_NAME}/ 
INDEX_SYSTOLE_START=2
INDEX_SYSTOLE_END=13

TARGET  = heartsolver

SRC = $(wildcard $(SRC_DIR)/*.cpp) 
OBJS = $(SRC:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o) 

all: heartdatapreparation $(TARGET)

$(TARGET): $(OBJS) 
	$(CXX) $(CFLAGS) $(PREFIX)/main.cpp $(OBJS) $(LIBS) -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CXX) $(CFLAGS) -c $< -o $@

# Compile patient specific data
heartdatapreparation:
	aprun -n 1 ./write ${DATA_DIR}/heartorg.h ${DATA_DIR}/heart.h \
	${PATIENT_DIRECTORY_NAME} ${INDEX_SYSTOLE_START} ${INDEX_SYSTOLE_END} \
	${PATIENT_NAME} submit.sh parameters 2018-3-296 0.0

# Installation in patient specific folder
install:
	mv ${DATA_DIR}/heart.h ${PATIENT_DIRECTORY_NAME}
	mv heartsolver ${PATIENT_DIRECTORY_NAME}
	mv submit.sh ${PATIENT_DIRECTORY_NAME}
	mv parameters ${PATIENT_DIRECTORY_NAME}

clean:
	-rm -f *.o core *.core main.o $(OBJS) $(TARGET) 

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin


