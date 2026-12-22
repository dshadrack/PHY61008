# Builds the simulation with gfortran, on Linux, macOS or Windows (MinGW).
#   make         optimised build
#   make debug   with runtime checks
#   make OPENMP= without OpenMP, if your compiler's threads library is missing
#   make clean

FC = gfortran
EXE = nbody
# Do not add -ffast-math (or -Ofast): it removes the compensated summation
OPENMP = -fopenmp
FFLAGS = -O3 -Wall $(OPENMP)
ARCH = -march=native

ifeq ($(OS),Windows_NT)
EXE = nbody.exe
# 32-bit Windows compilers otherwise use extended precision for some steps
ARCH += -msse2 -mfpmath=sse
endif

SRCS = constants.f90 system.f90 forces.f90 integrator_abm.f90 integrator_wh.f90 \
       integrator_radau.f90 simulation.f90 main.f90
OBJS = $(SRCS:%.f90=obj/%.o)

all: $(EXE)

$(EXE): $(OBJS)
	$(FC) $(FFLAGS) $(ARCH) -o $@ $(OBJS)

obj/%.o: %.f90
	@mkdir -p obj
	$(FC) $(FFLAGS) $(ARCH) -Jobj -c $< -o $@

debug: FFLAGS = -g -O1 -Wall -Wextra $(OPENMP) -fcheck=all -ffpe-trap=invalid,zero,overflow
debug: ARCH =
debug: clean $(EXE)

clean:
	rm -f obj/*.o obj/*.mod $(EXE)

obj/system.o: obj/constants.o
obj/forces.o: obj/system.o
obj/integrator_abm.o obj/integrator_wh.o obj/integrator_radau.o: obj/forces.o
obj/simulation.o: obj/integrator_abm.o obj/integrator_wh.o obj/integrator_radau.o
obj/main.o: obj/simulation.o

.PHONY: all debug clean
