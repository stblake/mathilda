/* sig_dpss.h — discrete prolate spheroidal (Slepian) sequences (sig_dpss.c). */
#ifndef MATHILDA_SIG_DPSS_H
#define MATHILDA_SIG_DPSS_H

#include <stdbool.h>
#include <stdint.h>

/* The K most concentrated length-M Slepian tapers for the time-halfbandwidth
 * product NW, as the rows of win (K x M), scipy.signal.windows.dpss: sym
 * false gives the periodic (DFT-even) tapers; l2norm true scales each to
 * unit energy (scipy norm=2), false to a maximum of 1 with scipy's
 * 'approximate' correction. ratios (may be NULL) receives the K
 * concentration ratios. False on a bad argument. */
bool sig_dpss(int64_t M, double NW, int64_t K, bool sym, bool l2norm, double* win, double* ratios);

#endif /* MATHILDA_SIG_DPSS_H */
