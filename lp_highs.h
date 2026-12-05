#ifndef LP_HIGHS_H
#define LP_HIGHS_H

#include <vector>

/* The interface to the HiGHS solver.  It lives in its own file because the HiGHS headers and
 * lp.h define enumerators with the same names (EQ, FREE).
 *
 * highs_solve: minimize cost.x subject to row_lower <= A x <= row_upper and
 * col_lower <= x <= col_upper, with A given column by column (start, index, value), and the
 * columns with is_int[j] != 0 integral (is_int may be empty).  Infinite bounds are
 * +-HUGE_VAL.  Uses the dual simplex method, or the interior point method followed by
 * crossover if ipm is true.  Returns 0 if optimal (and sets objective, x, row_dual, and the final
 * basis in col_basic and row_basic, which are left empty if there is none), 1 if
 * infeasible or unbounded, 2 on a time limit, 3 on any other error.
 */
int highs_solve(int num_rows, int num_cols, const std::vector<double>& cost,
                const std::vector<double>& col_lower, const std::vector<double>& col_upper,
                const std::vector<double>& row_lower, const std::vector<double>& row_upper,
                const std::vector<int>& start, const std::vector<int>& index,
                const std::vector<double>& value, const std::vector<char>& is_int,
                bool ipm, int verbose,
                double& objective, std::vector<double>& x, std::vector<double>& row_dual,
                std::vector<char>& col_basic, std::vector<char>& row_basic);

#endif
