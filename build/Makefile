PREFIX = $(shell dirname "$(shell pwd)")

INCL_DIR = $(PREFIX)/include
SRC_DIR = $(PREFIX)/src
OBJ_DIR = $(PREFIX)/obj
DATA_DIR = $(PREFIX)/data

CFLAGS  = `pkg-config --cflags dolfin` `pkg-config --cflags ufc-1` -I$(INCL_DIR)/ -I$(DATA_DIR)/ -g  
LIBS    = `pkg-config --libs dolfin`
CXX     = `pkg-config --variable=compiler dolfin`

TARGET  = heartsolver

SRC = $(wildcard $(SRC_DIR)/*.cpp) 
OBJS = $(SRC:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o) 

all: heartdatapreparation $(TARGET)

$(TARGET): $(OBJS) 
	$(CXX) $(CFLAGS) $(PREFIX)/main.cpp $(OBJS) $(LIBS) -o $@

$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp
	$(CXX) $(CFLAGS) -c $< -o $@

heartdatapreparation: 

install:

clean:
	-rm -f *.o core *.core main.o $(OBJS) $(TARGET) 

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin


