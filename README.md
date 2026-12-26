# feedback-lab

Control engineering in C11: PID loops, root locus, frequency response, state space and Kalman filtering, each checked against theory.

Plain C11 with only `libm`. Every law, formula or theorem the code relies on is stated in the theory handbook (`docs/theory`) with a figure, the function that implements it and the test that checks it numerically.

## Status

Work in progress. The first model and the theory handbook skeleton come in M1.

## Planned models

Control engineering: Second-order step response and PID tuning, Routh–Hurwitz stability criterion, Root locus, Bode plot and gain/phase margins, Nyquist stability criterion, State space controllability and pole placement, Linear quadratic regulator, Kalman filter, Inverted pendulum on a cart.

## License

MIT, see [LICENSE](LICENSE).
