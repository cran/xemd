/* SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
 * SPDX-License-Identifier: AGPL-3.0-or-later */
#include <Rinternals.h>
#include <string.h>
#include "libeemd/eemd.h"

/* libeemd writes each coordinate/value series into a caller-owned buffer. */
SEXP extremaPoints(SEXP signal) {
    const R_xlen_t n = XLENGTH(signal);
    double *buffers[4];
    for (int i = 0; i < 4; ++i)
        buffers[i] = (double *) R_alloc(n, sizeof(double));

    size_t maxima, minima;
    emd_find_extrema(REAL(signal), n, buffers[0], buffers[1], &maxima,
                     buffers[2], buffers[3], &minima);
    SEXP points = PROTECT(Rf_allocVector(VECSXP, 4));
    for (int i = 0; i < 4; ++i) {
        size_t count = i < 2 ? maxima : minima;
        SEXP column = PROTECT(Rf_allocVector(REALSXP, count));
        memcpy(REAL(column), buffers[i], count * sizeof(double));
        SET_VECTOR_ELT(points, i, column);
        UNPROTECT(1);
    }
    UNPROTECT(1);
    return points;
}
