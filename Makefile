CFLAGS ?= -O2 -Wall -Wextra -Wpedantic
# Use the Linux runtime library when the development symlink is unavailable.
LAPACK_LIBS ?= $(shell $(CC) -print-file-name=liblapack.so.3 | sed -n '/\//p')
ifeq ($(strip $(LAPACK_LIBS)),)
LAPACK_LIBS = -llapack -lblas
endif

SOURCES = Complex.c ComplexMatrix.c matrix.c matrix_spectral.c matrix_jordan.c SS_Model.c SS_Poles.c test_SS_Model.c
HEADERS = Complex.h ComplexMatrix.h matrix.h matrix_spectral_detail.h SS_Model.h
TEST_BINARY = build/test_SS_Model

.PHONY: all test
all: $(TEST_BINARY)

test: $(TEST_BINARY)
	"$(abspath $(TEST_BINARY))"

$(TEST_BINARY): $(SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -std=c11 $(CFLAGS) $(LDFLAGS) $(SOURCES) -o $@ $(LAPACK_LIBS) $(LDLIBS) -lm
