/* SPDX-License-Identifier: AGPL-3.0-or-later */
#include <R.h>
#include <Rinternals.h>
#include <stdlib.h> // for NULL
#include <R_ext/Rdynload.h>
#include <R_ext/RS.h>
#include <R_ext/Visibility.h>

/* .Call calls */
extern SEXP extremaPoints(SEXP);
extern SEXP _xemd_tvfCombine(SEXP, SEXP);
extern SEXP _xemd_tvfDenseSolve(SEXP, SEXP);
extern SEXP _xemd_tvfNormalSystem(SEXP, SEXP, SEXP);
extern SEXP _xemd_tvfPolynomials(SEXP, SEXP);
extern SEXP _xemd_tvfSuperLU(SEXP);

static const R_CallMethodDef CallEntries[] = {
    {"extremaPoints", (DL_FUNC) &extremaPoints, 1},
    {"_xemd_tvfCombine",      (DL_FUNC) &_xemd_tvfCombine,      2},
    {"_xemd_tvfDenseSolve",   (DL_FUNC) &_xemd_tvfDenseSolve,   2},
    {"_xemd_tvfNormalSystem", (DL_FUNC) &_xemd_tvfNormalSystem, 3},
    {"_xemd_tvfPolynomials",  (DL_FUNC) &_xemd_tvfPolynomials,  2},
    {"_xemd_tvfSuperLU",      (DL_FUNC) &_xemd_tvfSuperLU,      1},
    {NULL, NULL, 0}
};

extern void F77_NAME(slatecspline)(int *, double *, double *, int *, double *, double *, int *);
static R_NativePrimitiveArgType splineTypes[] = {
    INTSXP, REALSXP, REALSXP, INTSXP, REALSXP, REALSXP, INTSXP
};
static const R_FortranMethodDef FortranEntries[] = {
    {"slatecspline", (DL_FUNC) &F77_NAME(slatecspline), 7, splineTypes},
    {NULL, NULL, 0, NULL}
};

void attribute_visible R_init_xemd(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, FortranEntries, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
