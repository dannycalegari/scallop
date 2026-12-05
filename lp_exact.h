#ifndef LP_EXACT_H
#define LP_EXACT_H

#include <vector>
#include <string>
#include <gmp.h>

/* Exact certification of an optimal basis of a linear program
 *
 *     minimize c.x  subject to  A x = b,  x >= 0,
 *
 * with integer data, A given column by column (start, row, val).  A basis is given by the flags
 * col_basic (one for each column) and row_basic (one for each row: a basic logical variable means
 * that the row is redundant at that basis).  The basis is certified if
 *   - the basic solution x is feasible: x >= 0, and the basic logical variables are 0, and
 *   - the dual solution y (with B^T y = c_B) is feasible: c_j - A_j.y >= 0 for every column j.
 * Then c.x = b.y is the exact optimal value, by weak duality.  The basic solutions are computed
 * exactly, by a sparse LU factorization mod a prime and p-adic lifting with rational
 * reconstruction, and checked in exact integer arithmetic.
 *
 * Returns true if the basis is certified, and then sets value to the optimal value and, if x is not
 * NULL, x[0..N-1] (initialized by the caller) to the exact optimal solution.  Otherwise
 * returns false, and why says what failed.
 */
bool certify_basis(int m, int N, const std::vector<int>& start, const std::vector<int>& row,
                   const std::vector<long long>& val, const std::vector<long long>& b,
                   const std::vector<long long>& c, const std::vector<char>& col_basic,
                   const std::vector<char>& row_basic, mpq_t value, std::string& why, int verbose,
                   mpq_t* x = NULL);

/* Repair a basis in exact arithmetic: GLPK's exact (rational) simplex method, started from the
 * given basis (or from a basis of its own if that one is not a valid basis), run to optimality.
 * On success the flags hold an optimal basis.  Used when certify_basis fails because the
 * floating point solver stopped at a basis that is not exactly optimal.  Gives up after a minute. */
bool repair_basis(int m, int N, const std::vector<int>& start, const std::vector<int>& row,
                  const std::vector<long long>& val, const std::vector<long long>& b,
                  const std::vector<long long>& c, std::vector<char>& col_basic,
                  std::vector<char>& row_basic, int verbose);

#endif
