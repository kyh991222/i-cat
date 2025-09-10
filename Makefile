define build
	cd build;	$(MAKE) -j8 $@
endef
TOPDIR=../
include mods.mk

default:all
all: depend e_lib.a i_lib.a build install

depend:
	@$(call color_echo, Generating dependencies...)
	- (makedepf90 e_lib/*.f90 -b='' -nosrc >build/e_depend.mk)
	- (makedepf90 src/*.f90 -b='' -nosrc >build/depend.mk)
	- (makedepf90 i_lib/*.f90 -b='' -nosrc >build/i_depend.mk)

e_lib.a: depend
	@$(call color_echo, Building e_lib...)
	@$(call build)

i_lib.a: depend
	@$(call color_echo, Building i_lib...)
	@$(call build)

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
	- ( /bin/rm $(shell find -name "*.i90"))
	@$(call build)
	- /bin/rm -f $(TOPDIR)/bin/ipard.x
	- /bin/rm -rf ./bin
	- /bin/rm -f src/*.mod src/*.if90
	- /bin/rm -f i_lib/*.mod i_lib/*.i90
	- /bin/rm -f e_lib/*.mod e_lib/*.i90
	- /bin/rm -f build/*__genmod.f90
