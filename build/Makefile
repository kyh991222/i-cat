# Sources
VPATH=../src/
ICAT_OBJS=\
	$(call get_objs, ../src/e_) \
	$(call get_objs, ../src/c_)

default: all
all: build

ICAT_PATH=$(shell realpath --relative-to=$(TOPDIR)/bin $(shell pwd))
install:
	- ( cd $(TOPDIR)/bin; \
	for exe in $$(find $(ICAT_PATH) -name "*.x"); do \
		ln -fs $$exe; \
	done \
	)

clean:
	- ( cd $(TOPDIR)/bin && \
	for exe in $(shell find -name "*.x");do \
		/bin/rm -f $$exe; \
	done \
	)
	- /bin/rm -f *.x *.o *.a *.mod

include ../mods.mk
include prog.mk
include depend.mk
