# The 1D lattice model of FtsZ treadmilling with reservoir baths.
#
#   make             build the simulation, ./treadmilling_1d
#   make test        a short run, into raw/out_test, to check that everything is wired up
#   make figures     draw Figs. 4, S3, S4 and S5 of the paper from the reduced data in data/, into output/
#   make movies      Movies S1-S3 (repeats three short runs, needs ffmpeg for the MP4), into output/movies/
#   make clean       remove the binary and output/ (the runs in raw/ are kept)
#
# Reproducing the data from scratch: see README.md.

CXX      ?= g++
CXXFLAGS ?= -O3 -march=native -std=c++17 -Wall -Wextra -Isrc
PYTHON   ?= python3

SRC  = src/main.cpp src/system.cpp src/measure.cpp src/params.cpp
HDR  = src/params.hpp src/rng.hpp src/system.hpp src/measure.hpp

all: treadmilling_1d

treadmilling_1d: $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) -o $@ $(SRC)

test: treadmilling_1d
	./treadmilling_1d --out raw/out_test --steps 2e6

figures:
	$(PYTHON) figures/fig4.py
	$(PYTHON) figures/figS3.py
	$(PYTHON) figures/figS4.py
	$(PYTHON) figures/figS5.py

movies: treadmilling_1d
	$(PYTHON) figures/movies.py

clean:
	rm -f treadmilling_1d
	rm -rf output raw/out_test   # the other runs are results: never cleaned from here

.PHONY: all test figures movies clean
