# MD-MTK: the build is described in build/Makefile. This file passes every target on to
# it, so that "make", "make info", "make install", "make clean" ... also work from here.
# Variables given on the command line (COMPILER=..., PREFIX=...) are passed on as well.

TARGETS = all info install uninstall clean test_settle
.PHONY: ${TARGETS}
${TARGETS}:
	@${MAKE} -C build $@
