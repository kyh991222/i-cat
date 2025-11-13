##############################
# Edit i-meow/setting.mk for more flags
# Edit mods.mk for i-meow path
##############################
# Build target
define build
	cd build;	$(MAKE) -j8 $@
endef

default: qedeps depend build install

build: depend
	@$(call build)

test: depend
	@$(call build)

install:
	@$(call build)

depend:
	- (makedepf90 src/*.f90 -b='' -nosrc >build/depend.mk)

qedeps:
	@$(call build)
clean:
	@$(call build)
	- ( cd src; /bin/rm -f *.i90 *.o *.mod )
