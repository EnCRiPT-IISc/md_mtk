#OPT_FLAG=-O0 -fbounds-check
OPT_FLAG=-O3 -march=native -funroll-loops -ftree-vectorize
F90_FLAG= -ffree-line-length-none -cpp ${OPT_FLAG}
INCLUDE_FLAG=-I ~/.local/include -I /opt/homebrew/include
LIB_FLAG=-L ~/.local/lib -ljsonfortran -L /opt/homebrew/lib -lfftw3_omp -lfftw3 -lm \
         -Wl,-rpath,$(HOME)/.local/lib -Wl,-rpath,/opt/homebrew/lib
FC=mpifort
CC=mpicc
C_FLAG=-O3 -march=native -funroll-loops

OBJECTS=fftw3_mod.o consts.o random.o utils.o forcefield.o mpi_domain.o neigh_list.o velocity.o forces.o forces_avx.o mtk_class.o initial.o integrate.o snapshot_class.o
PROG=simulate
LIB=libmd_mtk.dylib

.PHONY: all clean
all: ${PROG} ${LIB}

${PROG}: ${OBJECTS} main.o
	${FC} ${OPT_FLAG} ${EXTRA_F_FLAG} ${OBJECTS} main.o ${LIB_FLAG} -o ${PROG}

${LIB}: ${OBJECTS} 
	${FC} ${OPT_FLAG} ${LIB_FLAG} -shared -o ${LIB} ${OBJECTS}

forces_avx.o: forces_avx.c sse2neon.h
	$(CC) $(C_FLAG) -c -fPIC $<

%.o: %.f90
	$(FC) $(F90_FLAG) ${INCLUDE_FLAG} -c -fPIC $<

main.o: consts.o mtk_class.o random.o
initial.o: mtk_class.o consts.o random.o utils.o forcefield.o
integrate.o: mtk_class.o consts.o
velocity.o: mtk_class.o consts.o random.o forcefield.o
forces.o: mtk_class.o consts.o forcefield.o utils.o fftw3_mod.o forces_avx.o
neigh_list.o: mtk_class.o consts.o
mpi_domain.o: mtk_class.o consts.o
snapshot_class.o: mtk_class.o
mtk_class.o: consts.o
forcefield.o: consts.o utils.o
utils.o: consts.o
random.o: consts.o
consts.o:
fftw3_mod.o:
 
clean:
	rm -f *.smod *.mod *.o *.so *.dylib simulate

