OPT_FLAG=-O3 -march=native -funroll-loops -ftree-vectorize
F90_FLAG= -ffree-line-length-none -cpp ${OPT_FLAG}
INCLUDE_FLAG=-I ~/.local/include -I /opt/homebrew/include
LIB_FLAG=-L ~/.local/lib -ljsonfortran -L /opt/homebrew/lib -lfftw3_omp -lfftw3 -lm \
         -Wl,-rpath,$(HOME)/.local/lib -Wl,-rpath,/opt/homebrew/lib
FC=mpifort
CC=mpicc
C_FLAG=-O3 -march=native -funroll-loops

OBJECTS=fftw3_mod.o consts.o random.o utils.o forcefield.o config_class.o mpi_domain.o neigh_list.o forces.o forces_sse.o mtk_class.o integrate.o main.o
PROG=simulate

${PROG}: ${OBJECTS}
	${FC} ${OPT_FLAG} ${OBJECTS} ${LIB_FLAG} -o ${PROG}

forces_sse.o: forces_sse.c sse2neon.h
	$(CC) $(C_FLAG) -c -fPIC $<

%.o: %.f90
	$(FC) $(F90_FLAG) ${INCLUDE_FLAG} -c -fPIC $<

main.o: mtk_class.o
integrate.o: mtk_class.o mpi_domain.o
mtk_class.o: consts.o random.o forcefield.o config_class.o mpi_domain.o neigh_list.o forces.o
forces.o: consts.o utils.o forcefield.o config_class.o mpi_domain.o neigh_list.o fftw3_mod.o
neigh_list.o: consts.o config_class.o
mpi_domain.o: consts.o config_class.o
config_class.o: consts.o random.o utils.o forcefield.o
forcefield.o: consts.o utils.o
utils.o: consts.o
random.o: consts.o
consts.o:
fftw3_mod.o:
 
clean:
	rm -f *.mod *.o *.so simulate 

