# Limit (Gruntz): a cancelling log difference read as -Infinity

Found while fixing issue #289 (2026-12-29). `2 ArcTanh[1 - 2 z] - Log[1 - z]`
tends to 0 as z -> 1 from above (each term tends to -Infinity, and they cancel:
`2 ArcTanh[1 - 2 z] = Log[1 - z] - Log[z] + I Pi` there). The series layer
answers 0. With the series layer out of the way (`Method -> "Gruntz"`, or a
series probe that bails as stuck), the Gruntz layer returns `-Infinity`, which
is wrong. Automatic currently reaches the series answer first. The #289 change
keeps that so: the side-assumption zero skip in `read_leading_term_limit` does
not apply to the last coefficient.

Fix direction: in the Gruntz layer, rewrite ArcTanh through Log before
comparing the most rapidly varying subexpressions, so the two logarithms
cancel symbolically instead of being read as a single dominant term.

Run `./Mathilda -file tasks/limit_gruntz_log_cancellation/repro.m`.
