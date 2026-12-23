CXX ?= g++
CXXFLAGS ?= -O3 -Wall -Wextra
OPENMP ?= -fopenmp
SBLITE ?= ../SBLite
DIMTYPES ?= ../DimTypes

.PHONY: all test
all: build/transfer

build/transfer: src/main.cpp src/model.hpp src/flight.hpp src/search.hpp Makefile
	@test -f "$(SBLITE)/Include/Maths/Tsit5.hpp" || { echo "Set SBLITE=<root of SBLite>"; exit 1; }
	@test -f "$(DIMTYPES)/Include/DimTypes.hpp" || { echo "Set DIMTYPES=<root of DimTypes>"; exit 1; }
	mkdir -p build/include
	ln -sfn "$$(realpath "$(SBLITE)/Include")" build/include/SpaceBallistics
	ln -sfn "$$(realpath "$(DIMTYPES)/Include")" build/include/DimTypes
	$(CXX) -std=gnu++23 $(CXXFLAGS) $(OPENMP) -Ibuild/include -MMD -MP -MF build/transfer.d $< -o $@

test: build/transfer
	./build/transfer --test

-include build/transfer.d
