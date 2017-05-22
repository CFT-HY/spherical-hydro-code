CC := gcc


# -DDIMENSIONLESS enables the dimensionless coupling version
# It's always possible to use -DSCALAR to disable the fluid
CFLAGS := -O3 -DDIMENSIONLESS


LIBS := -lm

OBJECTS := alloc.o main.o evolve.o potential.o energy.o eos.o \
	transport.o initial.o output.o parameters.o

BINARY := run/hydro

FILES := $(OBJECTS) $(BINARY)

all: hydro

hydro: $(OBJECTS)
	$(CC) $(CFLAGS) $(OBJECTS) $(LIBS) -o $(BINARY)

clean:
	rm -f $(FILES)

veryclean: clean
	rm -f *\~ *\#
