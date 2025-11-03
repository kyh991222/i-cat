define color_echo
	@echo -e "${KGRN}$(1)${KNRM}"
endef

include $(TOPDIR)/make.inc

DFLAGS+=
FFLAGS+=
# FFLAGS=$(FFLAGS_NOOPT) \
# 	-warn alignments -warn unused -warn usage \
# 	-check all -warn error

LDFLAGS+=

imeow_path=$(TOPDIR)/imeow/
IMEOW_FLAGS= \
	$(MOD_FLAG)$(imeow_path)/build

IMEOW_MODS=\
	$(imeow_path)/build/imeow.a \

# Quantum ESPRESSO libraries
MODFLAGS= \
	$(BASEMOD_FLAGS) \
	$(MOD_FLAG)$(TOPDIR)/PW/src \
	$(MOD_FLAG)$(TOPDIR)/dft-d3 \
	$(IMEOW_FLAGS)
QE_MODS=\
	$(TOPDIR)/PP/src/libpp.a \
	$(TOPDIR)/PW/src/libpw.a \
	$(TOPDIR)/KS_Solvers/libks_solvers.a \
	$(TOPDIR)/dft-d3/libdftd3qe.a \
	$(BASEMODS)
QE_DEPS= pwlibs

remove_flag = $(subst $(MOD_FLAG),,$(1))
mod_paths = $(wildcard $(call remove_flag,$(1))/*.mod)
mod_files = $(notdir $(call mod_paths,$(1)))
mod_names = $(patsubst %.mod, %, $(call mod_files,$(1)))
except_mods := $(foreach flag,$(MODFLAGS), $(call mod_names,$(flag)))
