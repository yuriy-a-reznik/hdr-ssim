# HDR-SSIM -- SSIM with constants set for the display (strict C89, requires only libm)
CC      = cc
CFLAGS  = -std=c89 -pedantic -Wall -Wextra -O2
LDLIBS  = -lm

all: hdrssim hdrssim_test table2

hdrssim: src/main.c src/hdrssim.c src/hdrssim.h
	$(CC) $(CFLAGS) -Isrc -o $@ src/main.c src/hdrssim.c $(LDLIBS)

hdrssim_test: src/selftest.c src/hdrssim.c src/hdrssim.h
	$(CC) $(CFLAGS) -Isrc -o $@ src/selftest.c src/hdrssim.c $(LDLIBS)

table2: paper/table2.c
	$(CC) $(CFLAGS) -o $@ paper/table2.c $(LDLIBS)

# Numerical checks of the formulas. Needs no data.
test: hdrssim_test
	./hdrssim_test

# Table 2 of the paper, from the stored scores of the images of UPIQ.
table: table2
	./table2 paper/upiq_sdr.txt paper/upiq_hdr.txt

# API documentation. Needs Doxygen.
docs:
	doxygen Doxyfile

clean:
	rm -f hdrssim hdrssim_test table2
	rm -rf docs/html

.PHONY: all test table docs clean
