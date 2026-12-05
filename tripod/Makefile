CC=g++
CFLAGS=-O3
IFLAGS=-I/sw/include -I/opt/local/include -I${CONDA_PREFIX}/include

all: tripod.o

tripod.o: tripod.cc tripod.h
	$(CC) $(CFLAGS) $(IFLAGS) -c tripod.cc

clean: 
	rm *.o
