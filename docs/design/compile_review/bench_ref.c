/* Native C references for docs/design/compile_review/bench.m.
 * Build: cc -O2 -ffp-contract=off -std=c99 bench_ref.c -lm -o /tmp/bench_ref
 * Prints ns/iteration for the scalar loops the bytecode VM is compared with. */
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <time.h>

static double now(void) {
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(void) {
    const long n = 10000000;
    volatile double sink;
    double t0, s; long i;

    t0 = now(); s = 0.;
    for (i = 1; i <= n; i++) s += i * 1.0001 - s * 0.5;
    sink = s; printf("arith-loop /iter   %6.2f\n", 1e9 * (now() - t0) / n);

    t0 = now(); s = 0.;
    for (i = 1; i <= n; i++) s += sin(i * 0.001) * cos(i * 0.002);
    sink = s; printf("sincos-loop /iter  %6.2f\n", 1e9 * (now() - t0) / n);

    t0 = now(); s = 0.;
    for (i = 1; i <= n; i++) s += sin(i * 0.001);
    sink = s; printf("sin-loop /iter     %6.2f\n", 1e9 * (now() - t0) / n);
    (void)sink;
    return 0;
}
