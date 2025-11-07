
SRC_EXT := f90
define get_objs
	$(foreach ext,$(SRC_EXT), \
		$(patsubst %.f90,%.o, \
			$(notdir $(wildcard ${1}*.$(ext)))))
endef
ICAT_OBJS=\
	$(call get_objs, ../src/e_) \
	$(call get_objs, ../src/c_)

build: i_berry.x i_simple.x
test: i_print_qe.x

berry=\
	i_berry_main.o \
	i_berry_vars.o
i_berry.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(berry)
	@$(call color_echo, Building i_berry.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(berry) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_pq=i_print_qe.o
i_print_qe.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(i_pq)
	@$(call color_echo, Building i_print_qe.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_pq) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

i_simple=\
	i_simple_main.o \
	i_simple_vars.o \
	i_simple_oam.o \
	i_simple_spin.o \
	i_simple_vel.o
i_simple.x: $(QE_MODS) $(IMEOW_MOD) $(ICAT_OBJS) $(i_simple)
	@$(call color_echo, Building i_simple.x...)
	$(LD) $(LDFLAGS) -o $@ \
	$(i_simple) $(ICAT_OBJS) $(IMEOW_MOD) $(QE_MODS) $(QELIBS)

$(IMEOW_MOD): FORCE
	- ( cd $(imeow_path); $(MAKE) )
FORCE:

