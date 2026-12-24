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

EXEC     := main$(EXE)
SRC      := $(wildcard *.cpp)
OBJ      := $(SRC:.cpp=.o)

CXX      := g++
CPPFLAGS := $(INCLUDES) -MMD -MP
CXXFLAGS := -std=c++20 -Wall -Wextra -g -O2

$(EXEC): $(OBJ)
	$(CXX) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.cpp
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -c -o $@ $<

-include $(OBJ:.o=.d)

.PHONY: run clean
run: $(EXEC)
	./$(EXEC)
clean:
	$(RM) $(EXEC) $(OBJ) $(OBJ:.o=.d)
