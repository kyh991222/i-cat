build: i_berry.x i_simple.x
test: i_print_qe.x

berry=$(call get_objs, ../src/i_berry_)
i_berry.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(berry)
	@$(call color_echo, Building i_berry.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(berry) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_simple=$(call get_objs, ../src/i_simple_)
i_simple.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(i_simple)
	@$(call color_echo, Building i_simple.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_simple) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_pq=i_print_qe.o
i_print_qe.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(i_pq)
	@$(call color_echo, Building i_print_qe.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_pq) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)
