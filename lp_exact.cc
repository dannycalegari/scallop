/* lp_exact.cc: exact certification of an optimal basis (see lp_exact.h).
 *
 * Method.  Let B be the basis matrix: the basic columns of A, and the unit vector e_i for each
 * basic logical variable (row i).  We compute the exact solutions of B z = b and B^T y = c_B
 * by Dixon's p-adic lifting: B is factored once mod a prime P (a sparse LU factorization, with
 * Markowitz-style pivoting to limit fill-in); then repeatedly z_t = B^-1 r mod P,
 * r <- (r - B z_t)/P, which builds the P-adic expansion of the solution.  The residuals r stay
 * small integers.  From time to time each entry is recovered as a fraction by rational
 * reconstruction, and the candidate is checked exactly (B Z = D b in integers, with D a common
 * denominator).  Finally the signs are checked: the basic x >= 0, the basic logical variables 0,
 * and every reduced cost c_j - A_j.y >= 0.  Most reduced costs are settled in floating point,
 * with a margin far above the rounding error; the others are checked exactly.
 */
#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <ctime>
#include <cstdint>
#include <gmp.h>
#include <glpk.h>
#include "lp_exact.h"

namespace {

typedef uint64_t u64;
typedef std::vector<std::pair<int, u64> > ModRow;
typedef std::vector<std::pair<int, long long> > IntCol;

u64 P = 2147483647ULL;    // the prime (2^31 - 1, or another if B is singular mod P)

inline u64 mulmod(u64 a, u64 b) { return (a * b) % P; }
u64 powmod(u64 a, u64 e) {
  u64 r = 1;
  a %= P;
  while (e) {
    if (e & 1) r = mulmod(r, a);
    a = mulmod(a, a);
    e >>= 1;
  }
  return r;
}
inline u64 invmod(u64 a) { return powmod(a, P - 2); }
inline u64 tomod(long long v) {
  long long r = v % (long long)P;
  if (r < 0) r += (long long)P;
  return (u64)r;
}

inline u64 tomod128(__int128 v) {
  __int128 r = v % (__int128)P;
  if (r < 0) r += (__int128)P;
  return (u64)r;
}

// A sparse LU factorization mod P of a square matrix, given by its rows (sorted by column).
struct SparseLU {
  int n;
  std::vector<int> prow, pcol;
  std::vector<u64> pivinv;
  std::vector<ModRow> U;                                  // the pivot row at each step
  std::vector<std::vector<std::pair<int, u64> > > L;      // (row, multiplier) at each step
  long long fill;

  static bool find(const ModRow& r, int c, u64& v) {
    size_t lo = 0, hi = r.size();
    while (lo < hi) {
      size_t mid = (lo + hi) / 2;
      if (r[mid].first < c) lo = mid + 1;
      else hi = mid;
    }
    if (lo < r.size() && r[lo].first == c) { v = r[lo].second; return true; }
    return false;
  }

  bool factor(std::vector<ModRow> rows) {
    n = (int)rows.size();
    prow.assign(n, -1); pcol.assign(n, -1); pivinv.assign(n, 0);
    U.assign(n, ModRow()); L.assign(n, std::vector<std::pair<int, u64> >());
    fill = 0;
    std::vector<std::vector<int> > cols(n);
    std::vector<int> colcnt(n, 0);
    for (int i = 0; i < n; ++i)
      for (auto& e : rows[i]) { cols[e.first].push_back(i); colcnt[e.first]++; }
    std::vector<char> rowact(n, 1), colact(n, 1);
    // active columns, kept in a list for the pivot search
    std::vector<int> active(n);
    for (int c = 0; c < n; ++c) active[c] = c;
    ModRow merged;
    for (int k = 0; k < n; ++k) {
      // the pivot column: an active column with fewest entries
      int best = -1, bi = -1;
      for (int q = 0; q < (int)active.size(); ++q) {
        int c = active[q];
        if (best < 0 || colcnt[c] < colcnt[best]) { best = c; bi = q; if (colcnt[c] <= 1) break; }
      }
      if (best < 0 || colcnt[best] <= 0) return false;      // singular mod P
      // the pivot row: the shortest active row with an entry in that column
      int pr = -1;
      u64 pv = 0;
      for (int i : cols[best]) {
        if (!rowact[i]) continue;
        u64 v;
        if (!find(rows[i], best, v)) continue;
        if (pr < 0 || rows[i].size() < rows[pr].size()) { pr = i; pv = v; }
      }
      if (pr < 0) return false;
      int pc = best;
      active[bi] = active.back();
      active.pop_back();
      prow[k] = pr; pcol[k] = pc; pivinv[k] = invmod(pv);
      rowact[pr] = 0; colact[pc] = 0;
      for (auto& e : rows[pr]) colcnt[e.first]--;
      const ModRow& R = rows[pr];
      for (int i : cols[pc]) {
        if (!rowact[i]) continue;
        u64 a;
        if (!find(rows[i], pc, a)) continue;
        u64 l = mulmod(a, pivinv[k]);
        L[k].push_back(std::make_pair(i, l));
        // rows[i] -= l * R
        const ModRow& S = rows[i];
        merged.clear();
        size_t p = 0, q = 0;
        while (p < S.size() || q < R.size()) {
          if (q == R.size() || (p < S.size() && S[p].first < R[q].first)) {
            merged.push_back(S[p]); ++p;
          } else if (p == S.size() || R[q].first < S[p].first) {
            int c = R[q].first;
            u64 v = (P - mulmod(l, R[q].second)) % P;
            if (v != 0) {
              merged.push_back(std::make_pair(c, v));
              if (colact[c]) { cols[c].push_back(i); colcnt[c]++; ++fill; }
            }
            ++q;
          } else {
            int c = S[p].first;
            u64 v = (S[p].second + P - mulmod(l, R[q].second)) % P;
            if (v != 0) merged.push_back(std::make_pair(c, v));
            else if (colact[c]) colcnt[c]--;
            ++p; ++q;
          }
        }
        rows[i].swap(merged);
      }
      U[k] = rows[pr];
      ModRow().swap(rows[pr]);
      std::vector<int>().swap(cols[pc]);
    }
    return true;
  }

  // z with B z = r (mod P); r is overwritten
  void solve(std::vector<u64>& r, std::vector<u64>& z) const {
    for (int k = 0; k < n; ++k) {
      u64 rp = r[prow[k]];
      if (rp == 0) continue;
      for (auto& e : L[k]) r[e.first] = (r[e.first] + P - mulmod(e.second, rp)) % P;
    }
    z.assign(n, 0);
    for (int k = n - 1; k >= 0; --k) {
      u64 s = r[prow[k]];
      for (auto& e : U[k]) {
        if (e.first == pcol[k]) continue;
        s = (s + P - mulmod(e.second, z[e.first])) % P;
      }
      z[pcol[k]] = mulmod(s, pivinv[k]);
    }
  }
};

// rational reconstruction of a mod M (0 <= a < M): n/d with |n|, d <= bound; false if none
bool ratrecon(mpz_t n, mpz_t d, const mpz_t a, const mpz_t M, const mpz_t bound) {
  mpz_t r0, r1, t0, t1, q, tmp;
  mpz_inits(r0, r1, t0, t1, q, tmp, NULL);
  mpz_set(r0, M); mpz_set(r1, a);
  mpz_set_ui(t0, 0); mpz_set_ui(t1, 1);
  while (mpz_cmp(r1, bound) > 0) {
    mpz_fdiv_q(q, r0, r1);
    mpz_set(tmp, r1); mpz_mul(r1, q, r1); mpz_sub(r1, r0, r1); mpz_set(r0, tmp);
    mpz_set(tmp, t1); mpz_mul(t1, q, t1); mpz_sub(t1, t0, t1); mpz_set(t0, tmp);
  }
  bool ok = (mpz_cmpabs(t1, bound) <= 0) && (mpz_sgn(t1) != 0);
  if (ok) {
    mpz_set(n, r1); mpz_set(d, t1);
    if (mpz_sgn(d) < 0) { mpz_neg(n, n); mpz_neg(d, d); }
    mpz_gcd(tmp, n, d);
    ok = (mpz_cmp_ui(tmp, 1) == 0);
  }
  mpz_clears(r0, r1, t0, t1, q, tmp, NULL);
  return ok;
}

// a vector of GMP integers
struct MpzVec {
  int n;
  mpz_t* a;
  explicit MpzVec(int n_) : n(n_) { a = new mpz_t[n]; for (int i = 0; i < n; ++i) mpz_init(a[i]); }
  ~MpzVec() { for (int i = 0; i < n; ++i) mpz_clear(a[i]); delete[] a; }
  __mpz_struct* operator[](int i) { return a[i]; }
};

/* Solve M z = rhs exactly, where M is the n x n matrix with columns Mcols, and lu its
 * factorization mod P.  On success, Z and D > 0 with M Z = D rhs (so z = Z/D). */
bool dixon(const SparseLU& lu, const std::vector<IntCol>& Mcols, const std::vector<long long>& rhs,
           MpzVec& Z, mpz_t D, int& iterations, int maxit) {
  int n = lu.n;
  // the residuals, in 128 bits: entries of M may be large (up to 2^53), and z[c] < P < 2^31
  std::vector<__int128> r(rhs.begin(), rhs.end()), acc(n);
  MpzVec X(n), Num(n), Den(n), chk(n);
  mpz_t pk, half, bound, v, tmp, num, den;
  mpz_inits(pk, half, bound, v, tmp, num, den, NULL);
  mpz_set_ui(pk, 1);
  std::vector<u64> rm(n), z;
  int next_try = 2;
  bool done = false;
  for (int t = 0; t < maxit && !done; ++t) {
    for (int i = 0; i < n; ++i) rm[i] = tomod128(r[i]);
    lu.solve(rm, z);
    for (int i = 0; i < n; ++i) if (z[i]) mpz_addmul_ui(X[i], pk, (unsigned long)z[i]);
    std::fill(acc.begin(), acc.end(), (__int128)0);
    for (int c = 0; c < n; ++c) {
      if (!z[c]) continue;
      for (auto& e : Mcols[c]) acc[e.first] += (__int128)e.second * (__int128)z[c];
    }
    for (int i = 0; i < n; ++i) {
      __int128 d = r[i] - acc[i];
      if (d % (__int128)P != 0) { mpz_clears(pk, half, bound, v, tmp, num, den, NULL); return false; }
      r[i] = d / (__int128)P;
    }
    mpz_mul_ui(pk, pk, (unsigned long)P);
    if (t + 1 < next_try) continue;
    next_try = std::max(next_try + 1, (next_try * 3) / 2);
    // rational reconstruction of every entry, with a running common denominator D
    mpz_fdiv_q_2exp(half, pk, 1);
    mpz_sqrt(bound, half);
    mpz_set_ui(D, 1);
    bool ok = true;
    for (int i = 0; i < n && ok; ++i) {
      mpz_mul(v, D, X[i]);
      mpz_mod(v, v, pk);
      mpz_set(tmp, v);
      if (mpz_cmp(tmp, half) > 0) mpz_sub(tmp, tmp, pk);
      if (mpz_cmpabs(tmp, bound) <= 0) {
        mpz_set(Num[i], tmp);
        mpz_set(Den[i], D);
      } else {
        if (!ratrecon(num, den, v, pk, bound)) { ok = false; break; }
        mpz_mul(D, D, den);
        mpz_set(Num[i], num);
        mpz_set(Den[i], D);
        if (mpz_cmp(D, bound) > 0) ok = false;
      }
    }
    if (!ok) continue;
    for (int i = 0; i < n; ++i) {
      mpz_divexact(tmp, D, Den[i]);
      mpz_mul(Z[i], Num[i], tmp);
      mpz_set_ui(chk[i], 0);
    }
    // the exact check: M Z = D rhs
    for (int c = 0; c < n; ++c) {
      if (mpz_sgn(Z[c]) == 0) continue;
      for (auto& e : Mcols[c]) {
        if (e.second > 0) mpz_addmul_ui(chk[e.first], Z[c], (unsigned long)e.second);
        else mpz_submul_ui(chk[e.first], Z[c], (unsigned long)(-e.second));
      }
    }
    ok = true;
    for (int i = 0; i < n && ok; ++i) {
      mpz_mul_si(tmp, D, (long)rhs[i]);
      if (mpz_cmp(chk[i], tmp) != 0) ok = false;
    }
    if (ok) { done = true; iterations = t + 1; }
  }
  mpz_clears(pk, half, bound, v, tmp, num, den, NULL);
  return done;
}

}  // namespace

bool certify_basis(int m, int N, const std::vector<int>& start, const std::vector<int>& row,
                   const std::vector<long long>& val, const std::vector<long long>& b,
                   const std::vector<long long>& c, const std::vector<char>& col_basic,
                   const std::vector<char>& row_basic, mpq_t value, std::string& why, int verbose,
                   mpq_t* x) {
  clock_t t0 = clock();
  if ((int)col_basic.size() != N || (int)row_basic.size() != m) { why = "no basis was available"; return false; }
  std::vector<int> bvar;                  // the basic variables: column j >= 0, or row i as -(i+1)
  for (int j = 0; j < N; ++j) if (col_basic[j]) bvar.push_back(j);
  for (int i = 0; i < m; ++i) if (row_basic[i]) bvar.push_back(-(i + 1));
  if ((int)bvar.size() != m) { why = "the basis has the wrong number of variables"; return false; }
  std::vector<IntCol> Bcols(m), BTcols(m);
  for (int q = 0; q < m; ++q) {
    int j = bvar[q];
    if (j >= 0) {
      for (int p = start[j]; p < start[j + 1]; ++p) if (val[p]) Bcols[q].push_back(std::make_pair(row[p], val[p]));
    } else {
      Bcols[q].push_back(std::make_pair(-j - 1, 1LL));
    }
    for (auto& e : Bcols[q]) BTcols[e.first].push_back(std::make_pair(q, e.second));
  }
  SparseLU lu, luT;
  const u64 primes[] = {2147483647ULL, 2147483629ULL, 2147483587ULL, 2147483579ULL};
  bool factored = false;
  for (u64 pr : primes) {
    P = pr;
    std::vector<ModRow> Brows(m), BTrows(m);
    for (int q = 0; q < m; ++q)
      for (auto& e : Bcols[q]) Brows[e.first].push_back(std::make_pair(q, tomod(e.second)));
    for (int i = 0; i < m; ++i)
      for (auto& e : BTcols[i]) BTrows[e.first].push_back(std::make_pair(i, tomod(e.second)));
    for (auto& r : BTrows) std::sort(r.begin(), r.end());
    if (lu.factor(Brows) && luT.factor(BTrows)) { factored = true; break; }
  }
  if (!factored) { why = "the basis matrix is singular"; return false; }
  double t_lu = (double)(clock() - t0) / CLOCKS_PER_SEC;

  int itx = 0, ity = 0;
  MpzVec Zx(m), Zy(m);
  mpz_t Dx, Dy, tmp;
  mpz_inits(Dx, Dy, tmp, NULL);
  std::vector<long long> cB(m, 0);
  for (int q = 0; q < m; ++q) if (bvar[q] >= 0) cB[q] = c[bvar[q]];
  bool ok = dixon(lu, Bcols, b, Zx, Dx, itx, 100000) && dixon(luT, BTcols, cB, Zy, Dy, ity, 100000);
  if (!ok) { why = "the exact solve did not converge"; mpz_clears(Dx, Dy, tmp, NULL); return false; }
  double t_solve = (double)(clock() - t0) / CLOCKS_PER_SEC;
  // primal feasibility
  for (int q = 0; q < m; ++q) {
    if (bvar[q] >= 0 && mpz_sgn(Zx[q]) < 0) { why = "the basic solution is not feasible"; mpz_clears(Dx, Dy, tmp, NULL); return false; }
    if (bvar[q] < 0 && mpz_sgn(Zx[q]) != 0) { why = "the basic solution violates a redundant row"; mpz_clears(Dx, Dy, tmp, NULL); return false; }
  }
  // dual feasibility: every reduced cost is >= 0
  std::vector<double> yd(m);
  bool finite = true;
  for (int i = 0; i < m; ++i) {
    mpq_t q;
    mpq_init(q);
    mpz_set(mpq_numref(q), Zy[i]);
    mpz_set(mpq_denref(q), Dy);
    mpq_canonicalize(q);
    yd[i] = mpq_get_d(q);
    if (!std::isfinite(yd[i])) finite = false;
    mpq_clear(q);
  }
  long long exact_checks = 0;
  for (int j = 0; j < N; ++j) {
    if (col_basic[j]) continue;
    if (finite) {
      double d = (double)c[j], s = std::fabs((double)c[j]);
      for (int p = start[j]; p < start[j + 1]; ++p) {
        double t = (double)val[p] * yd[row[p]];
        d -= t;
        s += std::fabs(t);
      }
      if (d > 1e-9 * (1.0 + s)) continue;
    }
    ++exact_checks;
    mpz_mul_si(tmp, Dy, (long)c[j]);
    for (int p = start[j]; p < start[j + 1]; ++p) {
      if (val[p] > 0) mpz_submul_ui(tmp, Zy[row[p]], (unsigned long)val[p]);
      else if (val[p] < 0) mpz_addmul_ui(tmp, Zy[row[p]], (unsigned long)(-val[p]));
    }
    if (mpz_sgn(tmp) < 0) { why = "the basis is not optimal: a column has negative reduced cost"; mpz_clears(Dx, Dy, tmp, NULL); return false; }
  }
  // the optimal value c_B . x_B
  mpz_set_ui(tmp, 0);
  for (int q = 0; q < m; ++q) if (bvar[q] >= 0 && cB[q]) {
    if (cB[q] > 0) mpz_addmul_ui(tmp, Zx[q], (unsigned long)cB[q]);
    else mpz_submul_ui(tmp, Zx[q], (unsigned long)(-cB[q]));
  }
  mpz_set(mpq_numref(value), tmp);
  mpz_set(mpq_denref(value), Dx);
  mpq_canonicalize(value);
  if (x != NULL) {   // the exact optimal solution: 0 off the basis, Zx/Dx on it
    for (int j = 0; j < N; ++j) mpq_set_ui(x[j], 0, 1);
    for (int q = 0; q < m; ++q) if (bvar[q] >= 0) {
      mpz_set(mpq_numref(x[bvar[q]]), Zx[q]);
      mpz_set(mpq_denref(x[bvar[q]]), Dx);
      mpq_canonicalize(x[bvar[q]]);
    }
  }
  if (verbose > 1) {
    std::cout << "exact certification: " << m << " x " << m << " basis, fill-in " << lu.fill << " + " << luT.fill
              << "; lifting " << itx << " + " << ity << " steps; denominators of " << mpz_sizeinbase(Dx, 10) << " and "
              << mpz_sizeinbase(Dy, 10) << " digits; " << exact_checks << " reduced costs checked exactly; "
              << "LU " << t_lu << " s, solves " << t_solve - t_lu << " s, total "
              << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
  }
  mpz_clears(Dx, Dy, tmp, NULL);
  return true;
}

bool repair_basis(int m, int N, const std::vector<int>& start, const std::vector<int>& row,
                  const std::vector<long long>& val, const std::vector<long long>& b,
                  const std::vector<long long>& c, std::vector<char>& col_basic,
                  std::vector<char>& row_basic, int verbose) {
  clock_t t0 = clock();
  int term = glp_term_out(GLP_OFF);
  glp_prob* lp = glp_create_prob();
  glp_set_obj_dir(lp, GLP_MIN);
  glp_add_rows(lp, m);
  for (int i = 0; i < m; ++i) glp_set_row_bnds(lp, i + 1, GLP_FX, (double)b[i], (double)b[i]);
  glp_add_cols(lp, N);
  for (int j = 0; j < N; ++j) {
    glp_set_col_bnds(lp, j + 1, GLP_LO, 0.0, 0.0);
    glp_set_obj_coef(lp, j + 1, (double)c[j]);
  }
  std::vector<int> ia(1, 0), ja(1, 0);
  std::vector<double> ar(1, 0.0);
  for (int j = 0; j < N; ++j)
    for (int p = start[j]; p < start[j + 1]; ++p)
      if (val[p]) { ia.push_back(row[p] + 1); ja.push_back(j + 1); ar.push_back((double)val[p]); }
  glp_load_matrix(lp, (int)ia.size() - 1, &ia[0], &ja[0], &ar[0]);
  bool have = ((int)col_basic.size() == N && (int)row_basic.size() == m);
  if (have) {
    for (int i = 0; i < m; ++i) glp_set_row_stat(lp, i + 1, row_basic[i] ? GLP_BS : GLP_NS);
    for (int j = 0; j < N; ++j) glp_set_col_stat(lp, j + 1, col_basic[j] ? GLP_BS : GLP_NL);
  } else {
    glp_adv_basis(lp, 0);
  }
  // a basis that is singular in floating point is replaced at once (glp_exact would complain)
  if (have && glp_factorize(lp) != 0) glp_adv_basis(lp, 0);
  glp_smcp parm;
  glp_init_smcp(&parm);
  parm.msg_lev = GLP_MSG_OFF;
  parm.tm_lim = 60000;        // milliseconds: an exact simplex from a poor start can take very long
  int ret = glp_exact(lp, &parm);
  if (ret == GLP_EBADB || ret == GLP_ESING) {   // the given basis was not valid: start from GLPK's own
    glp_adv_basis(lp, 0);
    ret = glp_exact(lp, &parm);
  }
  bool ok = (ret == 0 && glp_get_status(lp) == GLP_OPT);
  if (ok) {
    col_basic.assign(N, 0);
    row_basic.assign(m, 0);
    for (int j = 0; j < N; ++j) col_basic[j] = (glp_get_col_stat(lp, j + 1) == GLP_BS);
    for (int i = 0; i < m; ++i) row_basic[i] = (glp_get_row_stat(lp, i + 1) == GLP_BS);
  }
  if (verbose > 1) {
    std::cout << "exact repair of the basis (GLPK exact simplex): " << (ok ? "done" : "failed") << ", "
              << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
  }
  glp_delete_prob(lp);
  glp_term_out(term);
  return ok;
}
