
build: i_berry.x i_simple.x
test: i_print_qe.x

berry=\
	i_berry_main.o \
	i_berry_vars.o
i_berry.x: $(QE_MODS) $(IMEOW_MOD) e_lib.a i_lib.a $(berry)
	@$(call color_echo, Building i_berry.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(berry) $(LIBS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_pq=i_print_qe.o
i_print_qe.x: $(QE_MODS) $(IMEOW_MOD) e_lib.a i_lib.a $(i_pq)
	@$(call color_echo, Building i_print_qe.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_pq) $(LIBS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_simple=\
	i_simple_main.o \
	i_simple_vars.o \
	i_simple_oam.o \
	i_simple_spin.o \
	i_simple_vel.o
i_simple.x: $(QE_MODS) $(IMEOW_MOD) e_lib.a i_lib.a $(i_simple)
	@$(call color_echo, Building i_simple.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_simple) $(LIBS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

$(IMEOW_MOD): FORCE
	- ( cd $(imeow_path); $(MAKE) )
FORCE:

