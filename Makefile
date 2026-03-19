MAKEFLAGS += --no-builtin-rules --no-builtin-variables
FC := gfortran
FL := -std=gnu -fimplicit-none -frange-check -O3 -fmax-errors=10 -pedantic-errors -Waliasing -Wampersand \
      -Wcharacter-truncation -Wline-truncation -Wsurprising -Wno-tabs -Wunderflow -fopenmp
LD := $(FC) $(FL)
RM := rm -f

SRCS := poroelastic.f90
OBJS := $(addsuffix .o, $(SRCS))
PROG := poroelastic

.PHONY: all clean
all: $(PROG)

$(PROG): $(OBJS)
	$(LD) -o $@ $^
	rm $(OBJS)

$(OBJS): %.o: %
	$(FC) -c -o $@ $<

$(OBJS): $(MAKEFILE_LIST)

clean:
	$(RM) $(filter %.o, $(OBJS)) $(wildcard *.mod) $(PROG)
