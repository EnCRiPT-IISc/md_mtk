# MD-MTK: one Makefile for all supported machines.
#
# The settings are chosen from the operating system (found with uname) and the compiler:
#
#     system    COMPILER   wrappers            library
#     macOS     gnu        mpifort / mpicc     libmd_mtk.dylib
#     Linux     intel      mpiifx / mpiicx     libmd_mtk.so
#
# Layout (this file is in build/; ".." is the top folder of the package):
#     ../src       source files
#     ../tests     standalone test programs
#     .            object files and the internal module files (*.mod, *.smod)
#     ../bin       simulate
#     ../lib       the shared library
#     ../include   md_mtk.mod, the only module file a driver program needs
#
#   make                 build ../bin/simulate, the library and ../include/md_mtk.mod
#   make info            show the settings in use
#   make install         copy md_mtk.mod and the library (see PREFIX below)
#   make test_settle     build ./test_settle
#   make clean
#
# Run make in this folder, or in the top folder, whose Makefile passes every target on
# to this one.
#
# gfortran on Linux is not offered: the code uses the mpi_f08 module, which Intel MPI does
# not provide for gfortran.
#
# Anything particular to one machine (other paths, extra flags) goes in a file
# Makefile.local next to this one (in build/). It is read if it exists and is not tracked by git, so
# this file needs no local edits. Example Makefile.local:
#     FFTW_DIR = /opt/fftw-3.3.10
#     EXTRA_F_FLAG = -g

UNAME ?= $(shell uname -s)

ifeq (${UNAME},Darwin)
  COMPILER ?= gnu
else ifeq (${UNAME},Linux)
  COMPILER ?= intel
else
  $(error unsupported system "${UNAME}": add a block for it in the Makefile)
endif

# ── macOS (Apple Silicon), gfortran + Open MPI ────────────────────────────────────────
ifeq (${UNAME}-${COMPILER},Darwin-gnu)
  FC = mpifort
  CC = mpicc
  JSON_INC ?= ${HOME}/.local/include
  JSON_LIB ?= ${HOME}/.local/lib
  FFTW_DIR ?= /opt/homebrew
  OPT_FLAG  = -O3 -march=native -funroll-loops -ftree-vectorize -fopenmp-simd
  F90_FLAG  = -ffree-line-length-none -cpp ${OPT_FLAG} ${EXTRA_F_FLAG}
  C_FLAG    = -O3 -march=native -funroll-loops ${EXTRA_C_FLAG}
  MATH_LIB  = -lm
  LIB         = libmd_mtk.dylib
  SHARED_FLAG = -dynamiclib -install_name @rpath/libmd_mtk.dylib
  # the linker needs the SDK location
  export SDKROOT ?= $(shell xcrun --show-sdk-path)

# ── Linux x86-64, Intel oneAPI (ifx, icx, Intel MPI) ──────────────────────────────────
else ifeq (${UNAME}-${COMPILER},Linux-intel)
  FC = mpiifx
  CC = mpiicx
  JSON_INC ?= ${HOME}/.local/include/ifx
  JSON_LIB ?= ${HOME}/.local/lib
  FFTW_DIR ?= /usr/local
  # for debugging: make OPT_FLAG="-O0 -check bounds"
  OPT_FLAG  = -O3 -xHOST -ffast-math -no-prec-div -fp-model=fast -align array64byte -mprefer-vector-width=512 -flto -ftz -qopenmp-simd
  F90_FLAG  = -fpp ${OPT_FLAG} ${EXTRA_F_FLAG}
  C_FLAG    = -O3 -xHost -ffast-math -fp-model=fast -mprefer-vector-width=512 -flto -ftz -qopt-prefetch=4 -fimf-use-svml=true ${EXTRA_C_FLAG}
  MATH_LIB  =
  LIB         = libmd_mtk.so
  SHARED_FLAG = -shared

else
  $(error no settings for COMPILER=${COMPILER} on ${UNAME}; supported: macOS with gnu, Linux with intel)
endif

# machine-specific settings, if any (may override anything above)
-include Makefile.local

INCLUDE_FLAG = -I ${JSON_INC} -I ${FFTW_DIR}/include
LIB_FLAG     = -L ${JSON_LIB} -ljsonfortran -L ${FFTW_DIR}/lib -lfftw3_mpi -lfftw3 ${MATH_LIB}

TOP    = ..
SRC    = ${TOP}/src
BIN    = ${TOP}/bin
LIBOUT = ${TOP}/lib
INC    = ${TOP}/include

# sources are looked up in ${SRC}; consts.inc is included from there
VPATH = ${SRC}
INCLUDE_FLAG += -I ${SRC}

OBJECTS=fftw3_mod.o consts.o random.o utils.o forcefield.o settle_kern.o settle.o mpi_domain.o neigh_list.o velocity.o forces.o forces_avx.o mtk_class.o initial.o integrate.o snapshot_class.o md_mtk.o
PROG   = ${BIN}/simulate
LIBFILE = ${LIBOUT}/${LIB}
PUBMOD = ${INC}/md_mtk.mod

# where "make install" puts the two files a driver program needs:
#   md_mtk.mod -> ${MODDIR}     ${LIB} -> ${LIBDIR}
# Override on the command line, e.g.  make install PREFIX=/opt/md_mtk
PREFIX ?= ${HOME}/.local
MODDIR ?= ${PREFIX}/include/md_mtk
LIBDIR ?= ${PREFIX}/lib

.PHONY: all clean install uninstall info
all: ${PROG} ${LIBFILE} ${PUBMOD}

${PROG}: ${OBJECTS} main.o
	@mkdir -p ${BIN}
	${FC} ${OPT_FLAG} ${EXTRA_F_FLAG} ${OBJECTS} main.o ${LIB_FLAG} -o ${PROG}

${LIBFILE}: ${OBJECTS}
	@mkdir -p ${LIBOUT}
	${FC} ${OPT_FLAG} ${LIB_FLAG} ${SHARED_FLAG} -o ${LIBFILE} ${OBJECTS}

# md_mtk.mod is written here when md_mtk.o is compiled; the public copy goes to include/
${PUBMOD}: md_mtk.o
	@mkdir -p ${INC}
	cp md_mtk.mod ${PUBMOD}

info:
	@echo "system:    ${UNAME}"
	@echo "compiler:  ${COMPILER}  (${FC}, ${CC})"
	@echo "Fortran:   ${F90_FLAG}"
	@echo "C:         ${C_FLAG}"
	@echo "include:   ${INCLUDE_FLAG}"
	@echo "link:      ${LIB_FLAG}"
	@echo "built:     ${PROG}  ${LIBFILE}  ${PUBMOD}"
	@echo "install:   ${MODDIR}/md_mtk.mod  ${LIBDIR}/${LIB}"

install: ${LIBFILE} ${PUBMOD}
	mkdir -p ${MODDIR} ${LIBDIR}
	cp ${PUBMOD} ${MODDIR}/
	cp ${LIBFILE} ${LIBDIR}/
	@echo "installed ${MODDIR}/md_mtk.mod and ${LIBDIR}/${LIB}"
	@echo "driver:  ${FC} -I ${MODDIR} driver.f90 -L ${LIBDIR} -lmd_mtk -Wl,-rpath,${LIBDIR}"

uninstall:
	rm -f ${MODDIR}/md_mtk.mod ${LIBDIR}/${LIB}

# standalone check of the SETTLE kernels: make test_settle && ./test_settle
test_settle: ${TOP}/tests/test_settle.f90 consts.o settle_kern.o
	${FC} ${F90_FLAG} ${INCLUDE_FLAG} ${TOP}/tests/test_settle.f90 consts.o settle_kern.o -o test_settle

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
	rm -f *.smod *.mod *.o test_settle ${PROG} ${LIBOUT}/libmd_mtk.so ${LIBOUT}/libmd_mtk.dylib ${PUBMOD}
	-rmdir ${BIN} ${LIBOUT} ${INC} 2>/dev/null || true

