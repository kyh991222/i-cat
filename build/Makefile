PRJDIR=../
TOPDIR=$(PRJDIR)/../
E_LIB=$(PRJDIR)/e_lib
I_LIB=$(PRJDIR)/i_lib
SRCDIR=$(PRJDIR)/src
include $(PRJDIR)/mods.mk

VPATH=\
	$(SRCDIR) \
	$(E_LIB) \
	$(I_LIB)

SRC_EXT := f90
define get_objs
	$(foreach ext,$(SRC_EXT),$(patsubst %.f90,%.o,$(notdir $(wildcard ${1}/*.$(ext)))))
endef
E_OBJS=$(call get_objs,$(E_LIB))
I_OBJS=$(call get_objs,$(I_LIB))

LIBS=i_lib.a e_lib.a

default: all
all: e_lib.a i_lib.a build

e_lib.a: $(E_OBJS)
	@$(call color_echo, Building e_lib...)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

i_lib.a: $(I_OBJS)
	@$(call color_echo, Building i_lib...)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

include prog.mk

clean:
	- /bin/rm -f *depend.mk
	- /bin/rm -f *.x *.o *.a *.mod

include depend.mk
include e_depend.mk
include i_depend.mk