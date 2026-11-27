#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

extern SEXP vida_fast_stats(SEXP, SEXP, SEXP, SEXP, SEXP);
extern SEXP vida_fast_diag(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);

extern SEXP kernel_lote(SEXP, SEXP, SEXP, SEXP, SEXP);

static const R_CallMethodDef methods[] = {
    {"vida_fast_stats", (DL_FUNC) &vida_fast_stats, 5},
    {"vida_fast_diag", (DL_FUNC) &vida_fast_diag, 6},
    {"kernel_lote", (DL_FUNC) &kernel_lote, 5},
    {NULL, NULL, 0}
};

void attribute_visible R_init_weibullmotor(DllInfo *dll) {
    R_registerRoutines(dll, NULL, methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
