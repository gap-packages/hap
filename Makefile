CC = /usr/share/gap-4.14.0/gac
CFLAGS = -d
SRCS = src/anick.c
TARGETS = $(SRCS:.c=.so)

# Optional: Green and King's C code for minimal resolutions ("make groebner")
GKDIR    = $(CURDIR)/gk
GKPREFIX = $(GKDIR)/install
GKCC     = cc

.PHONY: all clean groebner groebner-clean

all: $(TARGETS)

%.so: %.c
	$(CC) $(CFLAGS) -o $@ $<

groebner: $(GKPREFIX)/bin/hap_resdriver

$(GKPREFIX)/lib/libmtx.a:
	cd $(GKDIR)/SharedMeatAxe && ./configure --prefix=$(GKPREFIX) --disable-shared --enable-static && $(MAKE) && $(MAKE) install

$(GKPREFIX)/lib/libmodres.a: $(GKPREFIX)/lib/libmtx.a
	cd $(GKDIR)/modular_resolution && ./configure --prefix=$(GKPREFIX) --disable-shared --enable-static CPPFLAGS=-I$(GKPREFIX)/include LDFLAGS=-L$(GKPREFIX)/lib && $(MAKE) -C src && $(MAKE) -C src install

$(GKPREFIX)/bin/hap_resdriver: $(GKDIR)/resdriver.c $(GKPREFIX)/lib/libmodres.a
	$(GKCC) -O2 -o $@ $< -I$(GKPREFIX)/include -I$(GKPREFIX)/include/modular_resolution $(GKPREFIX)/lib/libmodres.a $(GKPREFIX)/lib/libmtx.a -lm

clean:
	rm -f $(TARGETS)

groebner-clean:
	rm -rf $(GKPREFIX)
	-cd $(GKDIR)/SharedMeatAxe && $(MAKE) distclean
	-cd $(GKDIR)/modular_resolution && $(MAKE) distclean
