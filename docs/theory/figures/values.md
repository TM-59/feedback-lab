# Measured values

Written by `make theory-figs` (tests/theory_figs.c); do not edit by hand.

Fourth-order Runge-Kutta; every measured quantity is taken from the samples.

| Figure | Point | Value |
|---|---|---|
| step.svg | zeta = 0.1, wn = 1 | overshoot 0.729247614 (formula 0.729247614), peak time 3.157419 s (formula 3.157419 s) |
| step.svg | zeta = 0.3, wn = 1 | overshoot 0.372326105 (formula 0.372326105), peak time 3.293284 s (formula 3.293284 s) |
| step.svg | zeta = 0.5, wn = 1 | overshoot 0.163033535 (formula 0.163033535), peak time 3.627599 s (formula 3.627599 s) |
| step.svg | zeta = 0.7, wn = 1 | overshoot 0.045987910 (formula 0.045987910), peak time 4.399110 s (formula 4.399110 s) |
| step.svg | zeta = 1.0, wn = 1 | largest sample 0.999999957 in 20 s |
| envelope.svg | zeta = 0.1, wn = 1 | 14 extrema, 4/sigma = 40.000000 s (4/(zeta wn) = 40.000000 s); 2 % settling time 38.3833 s = 0.960 of 4/(zeta wn), bound 39.1705 s |
| envelope.svg | zeta = 0.2, wn = 1 | 7 extrema, 4/sigma = 20.000000 s (4/(zeta wn) = 20.000000 s); 2 % settling time 19.6019 s = 0.980 of 4/(zeta wn), bound 19.6622 s |
| envelope.svg | zeta = 0.3, wn = 1 | 4 extrema, 4/sigma = 13.333333 s (4/(zeta wn) = 13.333333 s); 2 % settling time 11.2301 s = 0.842 of 4/(zeta wn), bound 13.1973 s |
| envelope.svg | zeta = 0.4, wn = 1 | 4 extrema, 4/sigma = 10.000000 s (4/(zeta wn) = 10.000000 s); 2 % settling time 8.4093 s = 0.841 of 4/(zeta wn), bound 9.9980 s |
| envelope.svg | zeta = 0.5, wn = 1 | 4 extrema, 4/sigma = 8.000000 s (4/(zeta wn) = 8.000000 s); 2 % settling time 8.0763 s = 1.010 of 4/(zeta wn), bound 8.1117 s |
| envelope.svg | zeta = 0.6, wn = 1 | 4 extrema, 4/sigma = 6.666667 s (4/(zeta wn) = 6.666667 s); 2 % settling time 5.9430 s = 0.891 of 4/(zeta wn), bound 6.8919 s |
| envelope.svg | zeta = 0.7, wn = 1 | 4 extrema, 4/sigma = 5.714286 s (4/(zeta wn) = 5.714286 s); 2 % settling time 5.9788 s = 1.046 of 4/(zeta wn), bound 6.0696 s |
| envelope.svg | zeta = 0.8, wn = 1 | 4 extrema, 4/sigma = 5.000000 s (4/(zeta wn) = 5.000000 s); 2 % settling time 3.7558 s = 0.751 of 4/(zeta wn), bound 5.5286 s |
| pid.svg | m = 2 kg, b = 0.5 N s/m, zeta = 0.5, wn = 2 rad/s | kp = 8.000000 N/m, kd = 3.500000 N s/m, ki max = 16.000000 N/(m s) |
| pid.svg | PD, d = 4 N from 10 s | y(30 s) - r = 0.500000001 (d/kp = 0.500000000) |
| pid.svg | PID, ki = 6.400 N/(m s), d = 4 N from 10 s | largest y after 10 s 1.452143, y(30 s) - r = 3.860e-05 |
| routh-region.svg | s^3 + 2 s^2 + b s + c, 525 points | 170 stable, 100 with one and 255 with two unstable roots; 0 disagree with 0 < c < 2 b |
| routh-gain.svg | K = 1.000 | 0 unstable roots, largest real part -0.337641 |
| routh-gain.svg | K = 5.999 | 0 unstable roots, largest real part -0.000045 |
| routh-gain.svg | K = 6.001 | 2 unstable roots, largest real part 0.000045 |
| routh-gain.svg | K = 10.000 | 2 unstable roots, largest real part 0.154454 |
| locus-third-order.svg | K / (s (s + 1)(s + 2)) | asymptotes through -1.000000 at -60.0, 60.0 and 180.0 degrees; breakaway at -0.422649731 for K = 0.384900179; poles for K = 6: -3.000000+0.000000i, 0.000000+1.414214i, 0.000000-1.414214i |
| locus-circle.svg | K (s + 2) / (s (s + 1)) | branches meet at -0.585786438 (K = 0.171572875) and -3.414213562 (K = 5.828427125); 108 complex poles within 8.9e-16 of the circle |
| bode-magnitude.svg, bode-phase.svg | sqrt(10) / (s (s + 1)(s + 2)) | gain crossover 1.000000000 rad/s, phase margin 18.434949 degrees; phase crossover 1.414213562 rad/s, gain margin 1.897366596 (5.5630 dB) |
| bode-damping.svg | damping ratio 0.10 | phase margin 11.4206 degrees |
| bode-damping.svg | damping ratio 0.50 | phase margin 51.8273 degrees |
| bode-damping.svg | damping ratio 0.70 | phase margin 65.1564 degrees |
| bode-damping.svg | damping ratios 0.05 to 0.60 | phase margin within 3.32 degrees of 100 times the ratio |
| nyquist-curves.svg | 4 / (s + 1)^3 | 0 clockwise encirclements, 0 unstable closed-loop poles; the curve crosses the negative real axis at -0.500000 |
| nyquist-curves.svg | 10 / (s + 1)^3 | 2 clockwise encirclements, 2 unstable closed-loop poles; the curve crosses the negative real axis at -1.250000 |
| nyquist-delay.svg | K exp(-s) / s, 100 gains up to 20 | up to 6 unstable poles; 0 counts differ from the closed form |
| state-controllability.svg | delta = 1e-06 | gains 2e+06 and -2e+06, controllability 2.5e-07 |
| state-controllability.svg | delta = 1e-04 | gains 20000 and -19997, controllability 2.5e-05 |
| state-controllability.svg | delta = 1e-02 | gains 200 and -197.01, controllability 0.00248 |
| state-controllability.svg | delta from 1e-6 to 0.1 | largest gain within 6.1e-11 (relative) of 2 / delta |
| state-poles.svg | plant with four states | gains 36.5957, 18.4361, 14.7148, -0.3181; open-loop poles -1.9770-0.0000i 1.5903-0.0000i 0.1433-2.0284i 0.1433+2.0284i; placed poles within 9.6e-15 of the targets |
