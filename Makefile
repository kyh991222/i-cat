define build
	cd build;	$(MAKE) -j8 $@
endef
TOPDIR=../
include mods.mk

default:all
all: depend build install

depend:
	@$(call color_echo, Generating dependencies...)
	- (makedepf90 src/*.f90 -b='' -nosrc >build/depend.mk)

build: depend
	@$(call color_echo, Building src...)
	@$(call build)

test: depend
	@$(call color_echo, Building i_print_qe.x...)
	@$(call build)

install:
	@$(call color_echo, Installing icat...)
	- ( mkdir -p ./bin; cd ./bin;pwd; for exe in `find ../build -name "*.x"`;do ln -fs $$exe; done )
	- ( cd $(TOPDIR)/bin; for exe in `find ../icat/bin -name "*.x"`;do ln -fs $$exe; done)

clean:
	@$(call build)
	- /bin/rm -f $(TOPDIR)/bin/ipard.x
	- /bin/rm -rf ./bin
	- /bin/rm -f $(shell find -name "*.i90")
	- /bin/rm -f $(shell find -name "*.mod")
	- /bin/rm -f build/*__genmod.f90
