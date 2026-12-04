CC = /usr/share/gap-4.14.0/gac
CFLAGS = -d
SRCS = src/anick.c 
TARGETS = $(SRCS:.c=.so)

all: $(TARGETS)

%.so: %.c
	$(CC) $(CFLAGS) -o $@ $<

clean:
	rm -f $(TARGETS)

