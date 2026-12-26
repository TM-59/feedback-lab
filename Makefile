CC      ?= cc
CFLAGS  ?= -std=c11 -O2 -Wall -Wextra -Wpedantic -Werror
LDLIBS  += -lm
PYTHON  ?= python3

MODEL   := src/control.c
HEADERS := src/control.h

.PHONY: all test check clean
all: test_control

test_control: $(MODEL) tests/test_control.c $(HEADERS) tests/check.h
	$(CC) $(CFLAGS) -o $@ $(MODEL) tests/test_control.c $(LDLIBS)

# Unit tests of the models against theory.
test: test_control
	./test_control

# Build and tests.
check: all test

clean:
	rm -f test_control theory_figs
