CXX=g++
CXXFLAGS=-O3 -std=c++17 -Wall -Wextra -fopenmp

all: fit_radial

fit_radial: fit_radial.cpp
	$(CXX) $(CXXFLAGS) fit_radial.cpp -o fit_radial

run: fit_radial
	./fit_radial

plot:
	gnuplot plots.gp

clean:
	rm -f fit_radial

.PHONY: all run plot clean
