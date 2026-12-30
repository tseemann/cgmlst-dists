
CC = gcc
CFLAGS = -Wall -Wextra -Ofast -fopenmp
LIBSDIR =
LIBS = -lm

EXE = cgmlst-dists
PREFIX = $(HOME)/.local
TESTDIR = test

.PHONY: all check test clean
.DEFAULT: all

all: $(EXE)

$(EXE): main.c
	$(CC) $(CFLAGS) -o $(EXE) $< $(LIBSDIR) $(LIBS)

install: $(EXE)
	install -v -t $(PREFIX)/bin $(EXE)

clean:
	$(RM) *~ *.o $(EXE)

check: $(EXE)
	$(MAKE) -C $(TESTDIR) test

test: check
	
	
