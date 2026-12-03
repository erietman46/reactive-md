CXX=g++
CXXFLAGS=-O3 -std=c++17 -Wall -Wextra -fopenmp

all: fit_radial toy_eval

fit_radial: fit_radial.cpp histogram.hpp
	$(CXX) $(CXXFLAGS) fit_radial.cpp -o fit_radial

toy_eval: toy_eval.cpp histogram.hpp
	$(CXX) $(CXXFLAGS) toy_eval.cpp -o toy_eval

run: fit_radial
	./fit_radial

plot:
	gnuplot plots.gp

clean:
	rm -f fit_radial toy_eval

.PHONY: all run plot clean
