# Makefile for DEM project
FC = gfortran
FFLAGS = -O3 -Wall -Wextra -fopenmp

OBJS = params_mod.o particles_mod.o neighbour_search_mod.o forces_mod.o integrate_mod.o io_mod.o main.o
EXEC = dem_solver.exe
BENCHMARK_EXEC = benchmark.exe

all: $(EXEC) $(BENCHMARK_EXEC)

$(EXEC): $(OBJS)
	$(FC) $(FFLAGS) -o $@ $(OBJS)

$(BENCHMARK_EXEC): params_mod.o particles_mod.o neighbour_search_mod.o forces_mod.o integrate_mod.o io_mod.o benchmark_neighbour_search.o
	$(FC) $(FFLAGS) -o $@ $^

%.o: %.f90
	$(FC) $(FFLAGS) -c $<

# Dependencies
particles_mod.o: params_mod.o
neighbour_search_mod.o: params_mod.o particles_mod.o
forces_mod.o: params_mod.o particles_mod.o neighbour_search_mod.o
integrate_mod.o: params_mod.o particles_mod.o forces_mod.o
io_mod.o: params_mod.o particles_mod.o
main.o: params_mod.o particles_mod.o integrate_mod.o io_mod.o
benchmark_neighbour_search.o: params_mod.o particles_mod.o integrate_mod.o io_mod.o forces_mod.o neighbour_search_mod.o

clean:
	rm -f *.o *.mod $(EXEC) $(BENCHMARK_EXEC)

.PHONY: all clean
