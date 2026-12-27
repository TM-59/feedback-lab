/* Shared by the figure generators (tests/theory_figs.c and tests/figs_*.c). */
#ifndef FIGS_H
#define FIGS_H

#include <stdio.h>

/* docs/theory/figures/values.md, open while the figures are written. */
extern FILE *values;

/* The path of a file in the figure directory; valid until the next call. */
const char *fig_path(const char *name);

/* One per model, in tests/figs_<model>.c. Returns 0. */
int figs_routh(void);
int figs_locus(void);
int figs_bode(void);
int figs_nyquist(void);
int figs_state(void);

#endif
