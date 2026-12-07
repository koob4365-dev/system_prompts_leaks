# Ooura numerical comparison — native drivers
CC = gcc
CFLAGS = -Wall -O2 -std=c99

VENDOR = ../vendor
FFT1D = $(VENDOR)/fft1d
FFT2D = $(VENDOR)/fft2d
INTDE = $(VENDOR)

.PHONY: all clean

all: $(addprefix ../bin/, bench_fft1d bench_fft2d bench_intde bench_pi_agm pi_fftsg)

../bin/bench_fft1d: bench_fft1d.c $(FFT1D)/fftsg.c
	$(CC) $(CFLAGS) -I$(FFT1D) bench_fft1d.c $(FFT1D)/fftsg.c -lm -o $@

../bin/bench_fft2d: bench_fft2d.c $(FFT2D)/fftsg2d.c $(FFT2D)/fftsg.c $(FFT2D)/alloc.c
	$(CC) $(CFLAGS) -I$(FFT2D)/sample2d -I$(FFT2D) bench_fft2d.c \
		$(FFT2D)/fftsg2d.c $(FFT2D)/fftsg.c $(FFT2D)/alloc.c -lm -o $@

../bin/bench_intde: bench_intde.c
	$(CC) $(CFLAGS) bench_intde.c -lm -o $@

../bin/bench_pi_agm: bench_pi_agm.c
	$(CC) $(CFLAGS) bench_pi_agm.c -lm -o $@

../bin/pi_fftsg: $(FFT1D)/sample2/pi_fft.c $(FFT1D)/fftsg.c
	$(CC) $(CFLAGS) -I$(FFT1D) $(FFT1D)/sample2/pi_fft.c $(FFT1D)/fftsg.c -lm -o $@

clean:
	rm -f ../bin/bench_fft1d ../bin/bench_fft2d ../bin/bench_intde ../bin/bench_pi_agm ../bin/pi_fftsg