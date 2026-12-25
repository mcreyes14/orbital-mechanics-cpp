# Platform differences live here, and nowhere else
ifeq ($(OS),Windows_NT)
    # MSYS2: g++ finds Boost by itself (ucrt64/include)
    EXE       := .exe
    EIGEN_DIR ?= C:/msys64/mingw64/include
    INCLUDES  := -isystem $(EIGEN_DIR)
else
    # macOS: Homebrew (brew install eigen boost)
    EXE       :=
    BREW      := $(shell brew --prefix)
    EIGEN_DIR ?= $(BREW)/include/eigen3
    BOOST_DIR ?= $(BREW)/include
    INCLUDES  := -isystem $(EIGEN_DIR) -isystem $(BOOST_DIR)
endif

# Library: every .cpp in src/, compiled into build/
SRC      := $(wildcard src/*.cpp)
OBJ      := $(SRC:src/%.cpp=build/%.o)

# Example program: apps/example.cpp + the library
EXEC     := build/example$(EXE)
APP_OBJ  := build/apps/example.o

CXX      := g++
CPPFLAGS := -Iinclude $(INCLUDES) -MMD -MP
CXXFLAGS := -std=c++20 -Wall -Wextra -g -O2

$(EXEC): $(APP_OBJ) $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

build/apps/%.o: apps/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

build/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

-include $(OBJ:.o=.d) $(APP_OBJ:.o=.d)

.PHONY: run clean
run: $(EXEC)
	./$(EXEC)
clean:
	$(RM) -r build
