# Building rules for the program computing the 3P0 partial wave in p-space:
# it either solves the Lippmann-Schwinger equation non-perturbatively or
# perturbatively (with a non-perturbative core, i.e. in DWPT).

# The obtained phase shifts are then analysed within a Bayesian scheme
# for evaluating which counting is statistically favored: NDA (Weinberg)
# or an RGA-derived counting (modified Weinberg).

CC = gcc
CFLAGS = -g -I$(INCDIR)

INCDIR = $(HOME)/usr/include
LIBDIR = $(HOME)/usr/lib

o_ps_fit_3P0 = main-fit-3P0.o \
	bayesian-lib.o \
	fit-pert-counterterms.o \
	fit-non-pert-counterterms.o \
	lippmann-schwinger-gsl.o lippmann-schwinger-lib.o \
	lippmann-schwinger-perturbative-gsl.o \
	lippmann-schwinger-pert-sub-gsl.o \
	matrix.o potential-components-SFR.o \
	potential-components-SFR-n.o potential-components-SFR-c.o \
	potential-3P0-SFR.o 

ps_fit_3P0 : $(o_ps_fit_3P0)
	$(CC) $(CFLAGS) -o ps-fit-3P0 $(o_ps_fit_3P0) -lm -lgsl -lgslcblas
