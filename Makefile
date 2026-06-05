CC := gcc


# -DDIMENSIONLESS enables the dimensionless coupling version
# It's always possible to use -DSCALAR to disable the fluid
# Compiler flag -DBAG switches to BAG model.
# -DVANLEER switches to Van Leer advection instead of donor cell.
# -DWITH_E adds energy density to output
# -DDIM=[1,2,3] number of space dimensions (with spherical symmetry)
# -DPERIODIC_BC with periodic boundary conditions (DIM=1only)
# -DRIEMANN Riemann problem: specify Tin, interior temperature to heated blob
#CFLAGS := -O3 -DBAG -g
#CFLAGS := -O3 -DBAG -g -DWITH_E
CFLAGS := -O3 -DBAG -g -DDIM=1
#CFLAGS := -O3 -DBAG -g -DWITH_E -DDIM=1 -DPERIODIC_BC
#CFLAGS := -O3 -DBAG -g -DWITH_E -DDIM=1 -DPERIODIC_BC -DRIEMANN
#CFLAGS := -O3 -DBAG -g -DWITH_E -DDIM=1 -DPERIODIC_BC -DRIEMANN -DVANLEER


LIBS := -lm -lgsl -lgslcblas

OBJECTS := alloc.o main.o evolve.o potential.o energy.o eos.o \
	transport.o initial.o output.o parameters.o comms.o

BINARY := run/hydro
#BINARY := run/hydro-BAG-DIM1-PERIODIC-RIEMANN-VANLEER

FILES := $(OBJECTS) $(BINARY)

all: hydro

hydro: $(OBJECTS)
	$(CC) $(CFLAGS) $(OBJECTS) $(LIBS) -o $(BINARY)

clean:
	rm -f $(FILES)

veryclean: clean
	rm -f *\~ *\#
