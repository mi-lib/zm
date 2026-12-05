MAKEFILEGEN=`which zeda-makefile-gen`

all:
	@$(MAKEFILEGEN) export_header | make -f -
	@$(MAKEFILEGEN) lib | make -f -
cpp:
	@$(MAKEFILEGEN) export_header | make -f -
	@$(MAKEFILEGEN) lib | make -f - cpp
%.o: %.c
	@$(MAKEFILEGEN) lib | make -f - $@
clean:
	@$(MAKEFILEGEN) lib | make -f - clean
