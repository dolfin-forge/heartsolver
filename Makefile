CFLAGS  = `pkg-config --cflags unicorn` -I./ -I../  -g # frida: why debug?
LIBS    = `pkg-config --libs unicorn` 
CXX     = `pkg-config --variable=compiler dolfin`

TARGET  = heart
FORM_SRC =  unicorn/BF.cpp unicorn/MeanPressure.cpp  unicorn/NavierStokesPressure3D.cpp unicorn/NavierStokes3D.cpp 
SOLVER_SRC =  Leaflet.cpp MitralValve.cpp InflowProfile.cpp MBC_Function.cpp FormFactory.cpp Heart_Deformer.cpp  ALESolver.cpp SurfaceDistribution.cpp 

FORM_OBJ = ${FORM_SRC:.cpp=.o}
OBJECTS = ${SOLVER_SRC:.cpp=.o}

all: $(TARGET)

install:

clean:
	-rm -f *.o core *.core main.o $(OBJECTS) $(TARGET) $(FORM_OBJ) # fs $(FORM)

rmout:
	rm -f *.vtu *.pvd *.pvtu *.m log paraview.e* paraview.o* heartcray.* *.bin

forms:	$(FORM_SRC)
	$(MAKE) -C unicorn/

solver: $(OBJECTS)


$(TARGET): forms solver Heart_Solver.h
	$(CXX) $(CFLAGS) main.cpp $(FORM_OBJ) $(OBJECTS) $(LIBS) -o $@

.cpp.o:
	$(CXX) $(CFLAGS) -c $< 

