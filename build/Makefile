PRJDIR=../
TOPDIR=$(PRJDIR)/../
SRCDIR=$(PRJDIR)/src
include $(PRJDIR)/mods.mk

VPATH=\
	$(SRCDIR)

SRC_EXT := f90
define get_objs
	$(foreach ext,$(SRC_EXT),$(patsubst %.f90,%.o,$(notdir $(wildcard ${1}/*.$(ext)))))
endef

default: all
all: build

include prog.mk

clean:
	- /bin/rm -f *depend.mk
	- /bin/rm -f *.x *.o *.a *.mod

include depend.mk
