
build: i_berry.x

berry=\
	i_berry_main.o \
	i_berry_vars.o

i_berry.x: $(QE_MODS) e_lib.a i_lib.a $(berry)
	@$(call color_echo, Building i_berry.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(berry) $(LIBS) $(QE_MODS) $(QELIBS)
