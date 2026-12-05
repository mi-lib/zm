MAKEFILEGEN=$(shell which zeda-makefile-gen 2> /dev/null)
MAKEDEB=$(shell which zeda-deb-gen 2> /dev/null)

.PHONY: cpp doc test example

all:
ifeq ($(MAKEFILEGEN),)
	echo "ZEDA not installed."
else
	@$(MAKEFILEGEN) | make -f -
endif
cpp:
	@$(MAKEFILEGEN) | make -f - cpp
test:
	@$(MAKEFILEGEN) | make -f - test
doc:
	@$(MAKEFILEGEN) | make -f - doc
example:
	@$(MAKEFILEGEN) | make -f - example
clean:
	@$(MAKEFILEGEN) | make -f - clean
install:
	@$(MAKEFILEGEN) | make -f - install
uninstall:
	@$(MAKEFILEGEN) | make -f - uninstall
deb:
ifeq ($(MAKEDEB),)
	echo "ZEDA is not installed."
else
	@$(MAKEDEB)
endif
