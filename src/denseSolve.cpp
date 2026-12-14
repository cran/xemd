// SPDX-License-Identifier: AGPL-3.0-or-later
// DGELSD with the LAPACK configured for R and one real right-hand side.
#define R_NO_REMAP
#include <R_ext/Lapack.h>
#ifndef La_INT
#define La_INT int
#endif
typedef La_INT LapackInt;

#include <Rinternals.h>
#include <float.h>
#include <limits.h>
#include <string.h>

//' SPDX-FileCopyrightText: 2026 Alejandro Daniel Verri <averri@fi.uba.ar>
//' SPDX-License-Identifier: AGPL-3.0-or-later
//' Part of xemd: free software under the GNU Affero General Public License, version 3 or later, see <https://www.gnu.org/licenses/>.
//' Text and data mining reserved for any use not licensed under the AGPL-3: see <https://kanameishi.github.io/tdm-policy.html>.
//' @noRd
// [[Rcpp::export(rng = false)]]
SEXP tvfDenseSolve(SEXP design, SEXP signal)
{
    if (!Rf_isMatrix(design) || TYPEOF(design) != REALSXP || TYPEOF(signal) != REALSXP)
        Rf_error("DGELSD requires a double matrix and a double right-hand side");
    LapackInt rows = Rf_nrows(design), cols = Rf_ncols(design);
    if (rows < 1 || cols < 1 || XLENGTH(signal) != rows)
        Rf_error("DGELSD requires nonempty dimensions and one observation per row");

    LapackInt nrhs = 1, ldb = rows > cols ? rows : cols;
    double rcond = DBL_EPSILON * ldb; /* numpy.linalg.lstsq(rcond=None) */
    /* The solve overwrites both inputs. */
    double *a = (double *) R_alloc(XLENGTH(design), sizeof(double));
    double *b = (double *) R_alloc(ldb, sizeof(double));
    memcpy(a, REAL(design), XLENGTH(design) * sizeof(double));
    memcpy(b, REAL(signal), rows * sizeof(double));
    double *singular = (double *) R_alloc(rows < cols ? rows : cols, sizeof(double));

    LapackInt rank, info, lwork = -1, liwork = 0;
    double query = 0;
    F77_CALL(dgelsd)(&rows, &cols, &nrhs, a, &rows, b, &ldb, singular, &rcond, &rank,
           &query, &lwork, &liwork, &info);
    if (info != 0 || liwork < 1 || !(query >= 1 && query <= R_XLEN_T_MAX) ||
        (sizeof(LapackInt) == sizeof(int) && query > INT_MAX))
        Rf_error("DGELSD workspace query failed (INFO=%lld)", (long long) info);

    lwork = (LapackInt) query;
    double *work = (double *) R_alloc(lwork, sizeof(double));
    LapackInt *iwork = (LapackInt *) R_alloc(liwork, sizeof(LapackInt));
    F77_CALL(dgelsd)(&rows, &cols, &nrhs, a, &rows, b, &ldb, singular, &rcond, &rank,
           work, &lwork, iwork, &info);
    if (info != 0)
        Rf_error("DGELSD solve failed (INFO=%lld)", (long long) info);

    SEXP weights = PROTECT(Rf_allocVector(REALSXP, cols));
    memcpy(REAL(weights), b, cols * sizeof(double));
    UNPROTECT(1);
    return weights;
}
