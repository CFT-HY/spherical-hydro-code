CC := gcc


# -DDIMENSIONLESS enables the dimensionless coupling version
# It's always possible to use -DSCALAR to disable the fluid
# Compiler flag -DBAG switches to BAG model.
# -DVANLEER switches to Van Leer advection instead of donor cell.
#CFLAGS := -O3 -DBAG -g -I/usr/local/include/gsl
CFLAGS := -O3 -DBAG -g

LIBS := -lm -lgsl -lgslcblas

OBJECTS := alloc.o main.o evolve.o potential.o energy.o eos.o \
	transport.o initial.o output.o parameters.o comms.o

BINARY := run/hydro

FILES := $(OBJECTS) $(BINARY)

all: hydro

hydro: $(OBJECTS)
	$(CC) $(CFLAGS) $(OBJECTS) $(LIBS) -o $(BINARY)

clean:
	rm -f $(FILES)

veryclean: clean
	rm -f *\~ *\#
