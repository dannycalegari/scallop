#include <iostream>
#include <cmath>
#include "Highs.h"
#include "lp_highs.h"

int highs_solve(int num_rows, int num_cols, const std::vector<double>& cost,
                const std::vector<double>& col_lower, const std::vector<double>& col_upper,
                const std::vector<double>& row_lower, const std::vector<double>& row_upper,
                const std::vector<int>& start, const std::vector<int>& index,
                const std::vector<double>& value, const std::vector<char>& is_int,
                bool ipm, int verbose,
                double& objective, std::vector<double>& x, std::vector<double>& row_dual,
                std::vector<char>& col_basic, std::vector<char>& row_basic) {
  HighsLp hl;
  hl.num_col_ = num_cols;
  hl.num_row_ = num_rows;
  hl.sense_ = ObjSense::kMinimize;
  hl.col_cost_ = cost;
  hl.col_lower_ = col_lower;
  hl.col_upper_ = col_upper;
  hl.row_lower_ = row_lower;
  hl.row_upper_ = row_upper;
  for (double& b : hl.col_lower_) if (std::isinf(b)) b = -kHighsInf;
  for (double& b : hl.col_upper_) if (std::isinf(b)) b = kHighsInf;
  for (double& b : hl.row_lower_) if (std::isinf(b)) b = -kHighsInf;
  for (double& b : hl.row_upper_) if (std::isinf(b)) b = kHighsInf;
  hl.a_matrix_.format_ = MatrixFormat::kColwise;
  hl.a_matrix_.num_col_ = num_cols;
  hl.a_matrix_.num_row_ = num_rows;
  hl.a_matrix_.start_.assign(start.begin(), start.end());
  hl.a_matrix_.index_.assign(index.begin(), index.end());
  hl.a_matrix_.value_ = value;
  bool mip = false;
  for (char c : is_int) if (c) mip = true;
  if (mip) {
    hl.integrality_.assign(num_cols, HighsVarType::kContinuous);
    for (int j = 0; j < num_cols; ++j) if (is_int[j]) hl.integrality_[j] = HighsVarType::kInteger;
  }
  Highs highs;
  highs.setOptionValue("output_flag", verbose > 1);
  if (ipm && !mip) {
    highs.setOptionValue("solver", "ipm");
    highs.setOptionValue("run_crossover", "on");
  }
  if (highs.passModel(hl) == HighsStatus::kError) {
    std::cout << "HiGHS: could not load the linear program\n";
    return 3;
  }
  highs.run();
  HighsModelStatus ms = highs.getModelStatus();
  if (ms == HighsModelStatus::kTimeLimit) return 2;
  if (ms == HighsModelStatus::kInfeasible || ms == HighsModelStatus::kUnbounded ||
      ms == HighsModelStatus::kUnboundedOrInfeasible) return 1;
  if (ms != HighsModelStatus::kOptimal) {
    std::cout << "HiGHS linear programming error (" << highs.modelStatusToString(ms) << ")\n";
    return 3;
  }
  objective = highs.getInfo().objective_function_value;
  const HighsSolution& sol = highs.getSolution();
  x = sol.col_value;
  if (sol.dual_valid) row_dual = sol.row_dual;
  else row_dual.clear();
  const HighsBasis& basis = highs.getBasis();
  col_basic.clear();
  row_basic.clear();
  if (basis.valid) {
    col_basic.resize(num_cols);
    for (int j = 0; j < num_cols; ++j) col_basic[j] = (basis.col_status[j] == HighsBasisStatus::kBasic);
    row_basic.resize(num_rows);
    for (int i = 0; i < num_rows; ++i) row_basic[i] = (basis.row_status[i] == HighsBasisStatus::kBasic);
  }
  return 0;
}
