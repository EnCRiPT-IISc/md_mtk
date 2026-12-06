# ── Intel oneAPI / Linux x86-64 ──────────────────────────────────────────────────────
#OPT_FLAG=-O0 -check bounds
# OPT_FLAG=-O3 -xHOST -ffast-math -no-prec-div -fp-model=fast -align array64byte -mprefer-vector-width=512 -flto -ftz
# F90_FLAG= -fpp ${OPT_FLAG} ${EXTRA_F_FLAG}
# INCLUDE_FLAG=-I ~/.local/include/ifx -I /usr/local/include
# LIB_FLAG=-L ~/.local/lib -ljsonfortran -L /usr/local/lib -lfftw3_mpi -lfftw3 
#
# FC=mpiifx
# CC=mpiicx
# C_FLAG=-xHOST
# C_FLAG=-O3 -xHost -ffast-math -fp-model=fast -mprefer-vector-width=512 -flto -ftz -qopt-prefetch=4 -fimf-use-svml=true ${EXTRA_C_FLAG}
 
# ── Gfortran / Linux x86-64 ────────────────────────────────────────────────────────────
# OPT_FLAG  = -O3 -march=native -funroll-loops -ftree-vectorize
# F90_FLAG  = -ffree-line-length-none -cpp ${OPT_FLAG} ${EXTRA_F_FLAG}
# INCLUDE_FLAG = -I ~/.local/include/gfortran -I /usr/local/include
# LIB_FLAG  = -L ~/.local/lib -ljsonfortran -L /usr/local/lib -lfftw3_mpi -lfftw3
# FC = mpif90
# CC = mpicc
# C_FLAG = -O3 -march=native -funroll-loops ${EXTRA_C_FLAG}

# ── Apple Silicon / macOS (comment out the Intel block above, uncomment this) ─
 OPT_FLAG  = -O3 -march=native -funroll-loops -ftree-vectorize
 F90_FLAG  = -ffree-line-length-none -cpp ${OPT_FLAG} ${EXTRA_F_FLAG}
 INCLUDE_FLAG = -I ~/.local/include -I /opt/homebrew/include
 LIB_FLAG  = -L ~/.local/lib -ljsonfortran -L /opt/homebrew/lib -lfftw3_mpi -lfftw3 -lm
 FC = mpifort
 CC = mpicc
 C_FLAG = -O3 -march=native -funroll-loops ${EXTRA_C_FLAG}
 LIB = libmd_mtk.dylib
# (also replace -shared with -dynamiclib in the ${LIB} rule below)

OBJECTS=fftw3_mod.o consts.o random.o utils.o forcefield.o settle_kern.o settle.o mpi_domain.o neigh_list.o velocity.o forces.o forces_avx.o mtk_class.o initial.o integrate.o snapshot_class.o md_mtk.o
PROG=simulate
LIB=libmd_mtk.so

# where "make install" puts the two files a driver program needs:
#   md_mtk.mod -> ${MODDIR}     ${LIB} -> ${LIBDIR}
# Override on the command line, e.g.  make install PREFIX=/opt/md_mtk
# A .mod file belongs to one compiler: keep a separate MODDIR (and LIBDIR) per compiler.
PREFIX ?= ${HOME}/.local
MODDIR ?= ${PREFIX}/include/md_mtk
LIBDIR ?= ${PREFIX}/lib

.PHONY: all clean install uninstall
all: ${PROG} ${LIB}

${PROG}: ${OBJECTS} main.o
	${FC} ${OPT_FLAG} ${EXTRA_F_FLAG} ${OBJECTS} main.o ${LIB_FLAG} -o ${PROG}

${LIB}: ${OBJECTS} 
	${FC} ${OPT_FLAG} ${LIB_FLAG} -shared -o ${LIB} ${OBJECTS}

install: ${LIB}
	mkdir -p ${MODDIR} ${LIBDIR}
	cp md_mtk.mod ${MODDIR}/
	cp ${LIB} ${LIBDIR}/
	@echo "installed ${MODDIR}/md_mtk.mod and ${LIBDIR}/${LIB}"
	@echo "driver:  ${FC} -I ${MODDIR} driver.f90 -L ${LIBDIR} -lmd_mtk -Wl,-rpath,${LIBDIR}"

uninstall:
	rm -f ${MODDIR}/md_mtk.mod ${LIBDIR}/${LIB}

# standalone check of the SETTLE kernels: make test_settle && ./test_settle
test_settle: test_settle.f90 consts.o settle_kern.o
	${FC} ${F90_FLAG} ${INCLUDE_FLAG} test_settle.f90 consts.o settle_kern.o -o test_settle

forces_avx.o: forces_avx.c
	$(CC) $(C_FLAG) -c -fPIC $<

%.o: %.f90
	$(FC) $(F90_FLAG) ${INCLUDE_FLAG} -c -fPIC $<

main.o: md_mtk.o
md_mtk.o: mtk_class.o random.o forcefield.o consts.inc
initial.o: mtk_class.o consts.o random.o utils.o forcefield.o
integrate.o: mtk_class.o consts.o
velocity.o: mtk_class.o consts.o random.o forcefield.o
forces.o: mtk_class.o consts.o forcefield.o utils.o fftw3_mod.o forces_avx.o
neigh_list.o: mtk_class.o consts.o
mpi_domain.o: mtk_class.o consts.o
settle.o: mtk_class.o consts.o forcefield.o settle_kern.o
settle_kern.o: consts.o
snapshot_class.o: mtk_class.o
mtk_class.o: consts.o
forcefield.o: consts.o utils.o
utils.o: consts.o
random.o: consts.o
consts.o: consts.inc
fftw3_mod.o:
 
clean:
	rm -f *.smod *.mod *.o *.so *.dylib simulate test_settle

