/* The Nyquist stability criterion for the loop g(s) exp(-delay s) under unity feedback. */
#ifndef NYQUIST_H
#define NYQUIST_H

#include "tf.h"

/* The number Z of closed-loop poles in the right half-plane: the poles of g there plus the
 * clockwise encirclements of -1 by the open loop, counted along the edge of the right half-plane.
 * The edge passes poles of g on the imaginary axis on their right side. Unless encirclements is
 * NULL it gets the number of clockwise encirclements, negative when they run counterclockwise.
 * Returns -1 on bad input, for a delay with nn = nd, and when the curve runs through -1, that is
 * for closed-loop poles on the axis. */
int nyquist_count(const TransferFunction *g, double delay, int *encirclements);

#endif
