# =============================================================================
# Cross-platform GNU Makefile for IBMThermalPoisson (C++17)
# =============================================================================

CXX      ?= g++
CXXFLAGS ?= -std=c++17 -O3 -Wall -Wextra -Wpedantic -Iinclude

ifeq ($(OS),Windows_NT)
  LDFLAGS := -lpsapi
  EXE_EXT := .exe
  RM      := del /Q
else
  LDFLAGS :=
  EXE_EXT :=
  RM      := rm -f
endif

LIB_SRCS := src/geometry.cpp \
            src/geometry3d.cpp \
            src/mesh.cpp \
            src/mesh3d.cpp \
            src/finite_element.cpp \
            src/finite_element3d.cpp \
            src/sparse_matrix.cpp \
            src/linear_solver.cpp \
            src/assembler.cpp \
            src/solver.cpp \
            src/solver3d.cpp \
            src/io.cpp

CLI_BIN     := ibm_thermal_cli$(EXE_EXT)
TEST_BIN    := ibm_thermal_tests$(EXE_EXT)
EXAMPLE_BIN := custom_csg_example$(EXE_EXT)

.PHONY: all test example clean

all: $(CLI_BIN)

$(CLI_BIN): $(LIB_SRCS) src/main.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

$(TEST_BIN): $(LIB_SRCS) tests/test_suite.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

$(EXAMPLE_BIN): $(LIB_SRCS) examples/custom_csg_example.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

example: $(EXAMPLE_BIN)
	./$(EXAMPLE_BIN)

clean:
	$(RM) $(CLI_BIN) $(TEST_BIN) $(EXAMPLE_BIN) *.csv *.vtk *.png
