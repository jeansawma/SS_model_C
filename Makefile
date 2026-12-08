CFLAGS ?= -O2 -Wall -Wextra -Wpedantic
CXXFLAGS ?= -O2 -Wall -Wextra -Wpedantic
# Use the Linux runtime library when the development symlink is unavailable.
LAPACK_LIBS ?= $(shell $(CC) -print-file-name=liblapack.so.3 | sed -n '/\//p')
ifeq ($(strip $(LAPACK_LIBS)),)
LAPACK_LIBS = -llapack -lblas
endif

CORE_SOURCES = Complex.cpp matrix.cpp SS_Model.cpp test_SS_Model.cpp
SOURCES = $(CORE_SOURCES) ComplexMatrix.cpp
HEADERS = Complex.h ComplexMatrix.h matrix.h SS_Model.h SS_Port.h
TEST_BINARY = build/test_SS_Model
TEST_CORE_BINARY = build/test_SS_Model_core
TEST_CPP_BINARY = build/test_SS_Model_cpp
TEST_CORE_CPP_BINARY = build/test_SS_Model_core_cpp

.PHONY: all test test-core test-cpp test-core-cpp
all: $(TEST_BINARY)

test: $(TEST_BINARY)
	"$(abspath $(TEST_BINARY))"

test-core: $(TEST_CORE_BINARY)
	"$(abspath $(TEST_CORE_BINARY))"

test-cpp: $(TEST_CPP_BINARY)
	"$(abspath $(TEST_CPP_BINARY))"

test-core-cpp: $(TEST_CORE_CPP_BINARY)
	"$(abspath $(TEST_CORE_CPP_BINARY))"

$(TEST_BINARY): $(SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -std=c99 $(CFLAGS) $(LDFLAGS) -x c $(SOURCES) -x none -o $@ $(LAPACK_LIBS) $(LDLIBS) -lm

$(TEST_CORE_BINARY): $(CORE_SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CC) $(CPPFLAGS) -DSS_MODEL_ENABLE_POLES=0 -std=c99 $(CFLAGS) $(LDFLAGS) -x c $(CORE_SOURCES) -x none -o $@ $(LDLIBS) -lm

$(TEST_CPP_BINARY): $(SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -std=c++11 $(CXXFLAGS) $(LDFLAGS) $(SOURCES) -o $@ $(LAPACK_LIBS) $(LDLIBS) -lm

$(TEST_CORE_CPP_BINARY): $(CORE_SOURCES) $(HEADERS) Makefile
	mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) -DSS_MODEL_ENABLE_POLES=0 -std=c++11 $(CXXFLAGS) $(LDFLAGS) $(CORE_SOURCES) -o $@ $(LDLIBS) -lm
