CFLAGS  = `pkg-config --cflags unicorn` 
LIBS    = `pkg-config --libs unicorn` 
CXX     = `pkg-config --variable=compiler dolfin`


FORM_SRC = BF.cpp MeanPressure.cpp NavierStokesPressure3D.cpp NavierStokes3D.cpp 
FORM_OBJ = ${FORM_SRC:.cpp=.o}


all: $(FORM_OBJ)

install:

clean:
	-rm -f *.o core *.core $(FORM_OBJ) 
.cpp.o:
	$(CXX) $(CFLAGS) -c $< 
