# Platform differences live here, and nowhere else
ifeq ($(OS),Windows_NT)
    # MSYS2 (pacman -S mingw-w64-ucrt-x86_64-eigen3): g++ finds Boost by itself (ucrt64/include), but not Eigen
    EXE       := .exe
    EIGEN_DIR ?= C:/msys64/ucrt64/include/eigen3
    SPICE_DIR ?= $(subst \,/,$(USERPROFILE))/cspice
    INCLUDES  := -isystem $(EIGEN_DIR) -isystem $(SPICE_DIR)/include
    LDFLAGS   := -L$(SPICE_DIR)/lib
else
    # macOS: Homebrew (brew install eigen boost cspice)
    EXE       :=
    BREW      := $(shell brew --prefix)
    EIGEN_DIR ?= $(BREW)/include/eigen3
    BOOST_DIR ?= $(BREW)/include
    INCLUDES  := -isystem $(EIGEN_DIR) -isystem $(BOOST_DIR)
    LDFLAGS   := -L$(BREW)/lib
endif

# Library: every .cpp in src/, compiled into build/
SRC      := $(wildcard src/*.cpp)
OBJ      := $(SRC:src/%.cpp=build/%.o)

# Example program: apps/example.cpp + the library
EXEC     := build/example$(EXE)
APP_OBJ  := build/apps/example.o
CSV_EXEC := build/elements_csv$(EXE)
CSV_OBJ  := build/apps/elements_csv.o

# Tests: every tests/test_*.cpp is a separate program
TEST_SRC := $(wildcard tests/test_*.cpp)
TEST_OBJ := $(TEST_SRC:tests/%.cpp=build/tests/%.o)
TEST_EXEC:= $(TEST_SRC:tests/%.cpp=build/%$(EXE))

CXX      := g++
CPPFLAGS := -Iinclude $(INCLUDES) -MMD -MP
LDLIBS   := -lcspice
CXXFLAGS := -std=c++20 -Wall -Wextra -g -O2

$(EXEC): $(APP_OBJ) $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)
$(TEST_EXEC): build/%$(EXE): build/tests/%.o $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)
$(CSV_EXEC): $(CSV_OBJ) $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

build/apps/%.o: apps/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

build/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

build/tests/%.o: tests/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

-include $(OBJ:.o=.d) $(APP_OBJ:.o=.d) $(TEST_OBJ:.o=.d) $(CSV_OBJ:.o=.d)

.PHONY: run clean test csv
run: $(EXEC)
	./$(EXEC)
clean:
	$(RM) -r build
test: $(TEST_EXEC)
	@status=0; for t in $^; do echo "== $$t"; ./$$t || status=1; done; exit $$status
csv: $(CSV_EXEC)	
	./$(CSV_EXEC)