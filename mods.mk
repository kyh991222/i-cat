# I-MEOW path
imeow=../i-meow/
IMEOW_PATH=$(abspath $(dir $(filter %mods.mk,$(MAKEFILE_LIST)))/$(imeow))

# I-MEOW module
include $(IMEOW_PATH)/setting.mk
IMEOW_FLAGS=$(MOD_FLAG)$(IMEOW_PATH)/build
IMEOW_MOD=$(IMEOW_PATH)/build/imeow.a
MODFLAGS+=$(IMEOW_FLAGS)

# I-MEOW build
# Enforce rebuild of I-MEOW using FORCE dependency
$(IMEOW_MOD): FORCE
	( cd $(IMEOW_PATH) && $(MAKE) )
FORCE:
