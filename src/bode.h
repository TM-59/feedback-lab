/* Frequency response and stability margins of an open loop g(s) exp(-delay s). */
#ifndef BODE_H
#define BODE_H

#include "tf.h"

/* The response g(i w) exp(-i w delay) at the angular frequency w (rad/s). */
double complex loop_response(const TransferFunction *g, double delay, double w);

/* The magnitude in dB and the phase in radians at the ascending frequencies w[0..count-1] > 0. The
 * phase is continuous along the list, so its steps must be short enough to turn it by less than pi,
 * and it starts near -r pi / 2 for r integrators (pi lower for a negative gain). Returns 0, or -1
 * on bad input. */
int bode(const TransferFunction *g, double delay, const double *w, int count, double *db,
         double *phase);

typedef struct {
    double gain_margin;     /* the factor on the gain that brings the loop to the limit; INFINITY
                               when the phase never crosses -180 degrees in the range */
    double phase_crossover; /* rad/s, NaN when there is none */
    double phase_margin;    /* radians, INFINITY when the magnitude never crosses 1 in the range */
    double gain_crossover;  /* rad/s, NaN when there is none */
} Margins;

/* The margins from the crossings between the frequencies lo and hi. With several crossings the
 * margins are the smallest ones: the factor nearest to 1 and the angle nearest to 0. Returns 0, or
 * -1 on bad input. */
int loop_margins(const TransferFunction *g, double delay, double lo, double hi, Margins *m);

#endif
