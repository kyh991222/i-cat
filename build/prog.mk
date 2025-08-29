
build: i_berry.x
test: i_print_qe.x

berry=\
	i_berry_main.o \
	i_berry_vars.o
i_berry.x: $(QE_MODS) e_lib.a i_lib.a $(berry)
	@$(call color_echo, Building i_berry.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(berry) $(LIBS) $(QE_MODS) $(QELIBS)

i_pq=i_print_qe.o
i_print_qe.x: $(QE_MODS) e_lib.a i_lib.a $(i_pq)
	@$(call color_echo, Building i_print_qe.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_pq) $(LIBS) $(QE_MODS) $(QELIBS)
