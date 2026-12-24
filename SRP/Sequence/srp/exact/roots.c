/* Exact algebraic root bridge. Built against headers matching the very same
   FLINT shared library used by algebraic.A. No Python C-layout assumptions. */
#include <flint/fexpr.h>
#include <flint/fexpr_builtin.h>
#include <flint/fmpz_poly.h>
#include <flint/qqbar.h>
#include <stdlib.h>
#include <string.h>

const char *srpr_header_version(void) { return FLINT_VERSION; }
const char *srpr_runtime_version(void) { return flint_version; }
int srpr_parse(const char *text, long index, qqbar_t out) {
    fmpz_poly_t p;
    fmpz_poly_init(p);
    if (fmpz_poly_set_str(p, text)) {
        fmpz_poly_clear(p);
        return 0;
    }
    slong n = p->length;
    if (n < 2 || index < 1 || index >= n) {
        fmpz_poly_clear(p);
        return 0;
    }
    fexpr_t list, symbol, idx, expr;
    fexpr_init(list);
    fexpr_init(symbol);
    fexpr_init(idx);
    fexpr_init(expr);
    fexpr_ptr args = _fexpr_vec_init(n);
    for (slong i = 0; i < n; i++)
        fexpr_set_fmpz(args + i, p->coeffs + i);
    fexpr_set_symbol_builtin(symbol, fexpr_builtin_lookup("List"));
    fexpr_call_vec(list, symbol, args, n);
    fexpr_set_symbol_builtin(symbol, fexpr_builtin_lookup("PolynomialRootIndexed"));
    fexpr_set_si(idx, index);
    fexpr_call2(expr, symbol, list, idx);
    int ok = qqbar_set_fexpr(out, expr) && qqbar_is_real(out);
    _fexpr_vec_clear(args, n);
    fexpr_clear(list);
    fexpr_clear(symbol);
    fexpr_clear(idx);
    fexpr_clear(expr);
    fmpz_poly_clear(p);
    return ok;
}
