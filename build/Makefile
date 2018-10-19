PREFIX = $(shell dirname "$(shell pwd)")
INCL_DIR = $(PREFIX)/include
SRC_DIR = $(PREFIX)/src
OBJ_DIR = $(PREFIX)/obj
DATA_DIR = $(PREFIX)/data
UNICORN_DIR = $(PREFIX)/unicorn

CFLAGS  = `pkg-config --cflags dolfin` `pkg-config --cflags ufc-1` -I$(INCL_DIR)/ -I$(DATA_DIR) -I$(UNICORN_DIR) -g #-I../  -g # frida: why debug? `pkg-config --cflags ufc` 
LIBS    = `pkg-config --libs dolfin`
CXX     = `pkg-config --variable=compiler dolfin`

TARGET  = heart
FORM_SRC =  $(wildcard $(UNICORN_DIR)/*.cpp)                  # unicorn/BF.cpp unicorn/MeanPressure.cpp  unicorn/NavierStokesPressure3D.cpp unicorn/NavierStokes3D.cpp 
SOLVER_SRC = $(wildcard $(SRC_DIR)/*.cpp)                     #Leaflet.cpp MitralValve.cpp InflowProfile.cpp MBC_Function.cpp FormFactory.cpp Heart_Deformer.cpp  ALESolver.cpp SurfaceDistribution.cpp 

FORM_OBJ = ${FORM_SRC:.cpp=.o}
OBJS = $(SOLVER_SRC:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o)          # ${$(SRC_DIR)/$(SOLVER_SRC):%.cpp=$(SRC_DIR)/%.o}

all: $(TARGET)

install:

clean:
	-rm -f *.o core *.core main.o $(OBJS) $(TARGET) $(FORM_OBJ) # fs $(FORM)

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin

forms:	$(FORM_SRC)
#	$(MAKE) -C $(UNICORN_DIR)

solver: $(OBJS)

$(TARGET): forms solver $(INCL_DIR)/Heart_Solver.h
	$(CXX) $(CFLAGS) $(PREFIX)/main.cpp $(FORM_OBJ) $(OBJS) $(LIBS) -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CXX) $(CFLAGS) -c $< -o $@

