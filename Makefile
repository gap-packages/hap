GAC = /usr/share/gap-4.14.0/gac
GAC_CFLAGS = $(addprefix -p ,$(CFLAGS))
GAC_LDFLAGS = $(addprefix -L ,$(LDFLAGS))

SRCS = src/anick.c
TARGETS = $(SRCS:.c=.so)

# Optional: Green and King's C code for minimal resolutions, used by
# ResolutionPrimePowerGroup(G,n : engine:="groebner").
# Built by "make" only when gk/ holds resdriver.c and the two source trees
# (see gk/README); a failure there does not stop the rest of the build.
GKDIR    = $(CURDIR)/gk
GKPREFIX = $(GKDIR)/install
GKCC     = cc
GK_FOUND = $(and $(wildcard gk/resdriver.c),$(wildcard gk/SharedMeatAxe/configure.ac),$(wildcard gk/modular_resolution/configure.ac))

.PHONY: all clean groebner groebner-optional groebner-check groebner-clean

all: $(TARGETS) $(if $(GK_FOUND),groebner-optional)

%.so: %.c
	$(GAC) -d $(GAC_CFLAGS) $(GAC_LDFLAGS) -o $@ $<

clean:
	rm -f $(TARGETS)

groebner-optional:
	@$(MAKE) groebner || echo "HAP: the optional Groebner engine in gk/ was not built (see gk/README); everything else is unaffected."

groebner: groebner-check $(GKPREFIX)/bin/hap_resdriver

groebner-check:
	@test -n "$(GK_FOUND)" || { echo "HAP: gk/ needs resdriver.c, SharedMeatAxe and modular_resolution; see gk/README."; exit 1; }

# The git repositories have no configure script: make one if missing.
$(GKDIR)/SharedMeatAxe/configure:
	cd $(GKDIR)/SharedMeatAxe && autoreconf -fi

$(GKDIR)/modular_resolution/configure:
	cd $(GKDIR)/modular_resolution && autoreconf -fi

$(GKPREFIX)/lib/libmtx.a: | $(GKDIR)/SharedMeatAxe/configure
	cd $(GKDIR)/SharedMeatAxe && ./configure --prefix=$(GKPREFIX) --disable-shared --enable-static CC=$(GKCC) && $(MAKE) && $(MAKE) install

$(GKPREFIX)/lib/libmodres.a: $(GKPREFIX)/lib/libmtx.a | $(GKDIR)/modular_resolution/configure
	cd $(GKDIR)/modular_resolution && ./configure --prefix=$(GKPREFIX) --disable-shared --enable-static CC=$(GKCC) CPPFLAGS=-I$(GKPREFIX)/include LDFLAGS=-L$(GKPREFIX)/lib && $(MAKE) -C src && $(MAKE) -C src install

$(GKPREFIX)/bin/hap_resdriver: $(GKDIR)/resdriver.c $(GKPREFIX)/lib/libmodres.a
	$(GKCC) -O2 -o $@ $< -I$(GKPREFIX)/include -I$(GKPREFIX)/include/modular_resolution $(GKPREFIX)/lib/libmodres.a $(GKPREFIX)/lib/libmtx.a -lm

groebner-clean:
	rm -rf $(GKPREFIX)
	-cd $(GKDIR)/SharedMeatAxe && $(MAKE) distclean
	-cd $(GKDIR)/modular_resolution && $(MAKE) distclean
