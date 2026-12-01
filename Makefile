# fastCOND.  Linux: make   (g++ 9 or later, with OpenMP)
#            Windows: make CC=gcc CXX=g++   (from the bash of Rtools 4.4)
# ARCH=-march=native builds for this CPU; the default runs on any x86-64 CPU with AVX2 (Haswell, 2013, or later).
# Third-party code in third_party/: Eigen 3.4.0 (headers, MPL-2.0) and libdeflate 1.22 (MIT).
TP       = third_party
BUILD   ?= build
CXX     ?= g++
CC      ?= gcc
ARCH    ?= -march=haswell -mtune=generic
CXXFLAGS = -O3 $(ARCH) -std=c++17 -fopenmp -Wall -Wno-unused-result -DEIGEN_DONT_PARALLELIZE
CFLAGS   = -O2 $(ARCH)
ifeq ($(OS),Windows_NT)
CXXFLAGS += -Wa,-muse-unaligned-vector-move
STATIC    = -static
endif
INC      = -I$(TP)/eigen -I$(TP)/libdeflate
SRC      = src/main.cpp src/util.cpp src/io.cpp src/cojo.cpp src/plot.cpp
OBJ      = $(SRC:src/%.cpp=$(BUILD)/%.o)
LD_SRC   = $(wildcard $(TP)/libdeflate/lib/*.c) $(TP)/libdeflate/lib/x86/cpu_features.c
LD_OBJ   = $(LD_SRC:$(TP)/%.c=$(BUILD)/%.o)
EXE     ?= fastCOND

all: $(EXE)
$(EXE): $(OBJ) $(LD_OBJ)
	$(CXX) $(CXXFLAGS) $(STATIC) -o $(EXE) $(OBJ) $(LD_OBJ) -lpthread -lm
	@./$(EXE) --version
$(BUILD)/%.o: src/%.cpp src/*.hpp
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) $(INC) -c -o $@ $<
$(BUILD)/%.o: $(TP)/%.c
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) -I$(TP)/libdeflate -c -o $@ $<
clean:
	rm -rf $(BUILD) $(EXE) $(EXE).exe
.PHONY: all clean
