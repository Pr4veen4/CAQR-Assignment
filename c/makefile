CC = gcc
CFLAGS = -O2
LIBS = -llapack -lblas -lm

all:
	$(CC) main.c tsqr.c $(CFLAGS) $(LIBS) -o tsqr

run:
	./tsqr

clean:
	rm -f tsqr
