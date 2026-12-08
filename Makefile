CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
# Use the Linux runtime library when the development symlink is unavailable.
LAPACK_LIBS ?= $(shell $(CXX) -print-file-name=liblapack.so.3 | sed -n '/\//p')
ifeq ($(strip $(LAPACK_LIBS)),)
LAPACK_LIBS = -llapack -lblas
endif

SOURCES = Complex.cpp ComplexMatrix.cpp matrix.cpp matrix_spectral.cpp matrix_jordan.cpp SS_Model.cpp test_SS_Model.cpp
HEADERS = Complex.h ComplexMatrix.h matrix.h matrix_spectral_detail.h SS_Model.h
TEST_BINARY = build/test_SS_Model

.PHONY: all test
all: $(TEST_BINARY)

test: $(TEST_BINARY)
	"$(abspath $(TEST_BINARY))"

$(TEST_BINARY): $(SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -std=c++11 $(CXXFLAGS) $(LDFLAGS) $(SOURCES) -o $@ $(LAPACK_LIBS) $(LDLIBS)
