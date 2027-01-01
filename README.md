Set of programs for analyzing power counting in nuclear EFT from a Bayesian point of view.

They depend on the gsl libraries. In Debian 13.7 the relevant packages can be installed with

```bash
$ sudo apt-get install gsl-bin libsgl28 libgsl-dev 
```
but the specifics may depend on your distribution.

Currently, it only analyzes the 3P0 partial wave following the Bayesian formalism of https://arxiv.org/abs/2612.31545
by Combes, Sharma and Platter.

The implementation of the calculation of the phase shifts is somewhat different though: it uses the same potentials
for the NDA (or Weinberg) and RGA (or modified Weinberg) calculations, and uses the most simple type of spectral
regularization for the two-pion exchange contributions. The Lippmann-Schwinger and distorted-wave perturbative
codes are my own.

To build the program simply type $ make ps_fit_3P0 and then run $ ./ps-fit-3P0 ; the output is the file
log-MW-over-W.plot which is the log-Bayes preference for modified Weinberg over Weinberg. The first column
is the maximum cutoff over which one marginalizes, while the second, third and fourth columns are
the "share-cbar", "last correction" and "naturalness-only" criteria from the aforementioned preprint.

This is work in progress and unfortunately the repository does not come with proper documentation
for the moment.
