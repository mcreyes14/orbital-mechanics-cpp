# Platform differences live here, and nowhere else
ifeq ($(OS),Windows_NT)
    EXE       := .exe
    EIGEN_DIR ?= C:/msys64/mingw64/include
else
    EXE       :=
    EIGEN_DIR ?= $(shell brew --prefix)/include/eigen3
endif

EXEC     := main$(EXE)
SRC      := $(wildcard *.cpp)
OBJ      := $(SRC:.cpp=.o)

CXX      := g++
CPPFLAGS := -isystem $(EIGEN_DIR) -MMD -MP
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
