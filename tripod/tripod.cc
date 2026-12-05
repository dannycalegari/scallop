/* tripod.cc
 *
 * Computes  sup { phi(C) / 2D(phi) : phi in Q_ell }  for a homologically trivial chain C
 * in a free group F_k, where Q_ell is the space of homogeneous counting quasimorphisms
 * of length <= ell.  This is the quantity that "-train -sup" computes, by a different method.
 *
 * Method.  A tripod of length ell-1 is a triple (x,y,z) of reduced words of length ell-1 with
 * distinct first letters.  Its boundary is the chain of non-cyclic words Xy + Yz + Zx, where
 * X = x^{-1}.  For phi in Q_ell (antisymmetric, all words of length ell), the tripod lemma of
 * Calegari-Walker ("Surface subgroups from linear programming", first arXiv version, section
 * "The geometry of Q_ell") gives  D(phi) = 2 max_tau phi(tau).  So the quantity is half of
 *
 *     max phi(C)  over phi in Q_ell / H^1,  subject to  2 phi(tau) <= 1  for every tripod tau.
 *
 * Variables: Q_ell / H^1 is coordinatized by antisymmetric functions on reduced words of
 * length ell (one coordinate per pair {w, w^-1}), modulo antisymmetrized coboundaries and
 * homomorphisms.  We fix a gauge: row reduction mod a prime finds pivot coordinates for this
 * kernel.  If the kernel restricted to them is invertible mod p, it is invertible over Q.
 * The remaining coordinates parametrize Q_ell / H^1.
 *
 * Constraints are generated as needed.  Given phi, the most violated tripod maximizes
 * W(x,y) + W(y,z) + W(z,x), where W(x,y) = phi(Xy).  This is a heaviest-triangle search,
 * N^3 for N legs.  The loop runs in floating point (GLPK) until nothing is violated.  An l1 box
 * sum|t| <= M keeps the floating point relaxations bounded.
 *
 * Certification, in exact arithmetic:
 * First the final GLPK basis is certified directly: its dim active rows form a square system A;
 * A t = 1 and A^T y = c are solved exactly by p-adic lifting (LU mod p, Dixon), and the answer
 * is certified if y >= 0 and t satisfies every tripod constraint exactly.  If that fails:
 *   upper bound: an exact dual certificate (GLPK's dual multipliers rounded to rationals, checked
 *                exactly: y >= 0 and sum y_r rows = objective, so sum y_r bounds the LP by weak
 *                duality); if that fails, the optimum of a relaxation (the tripod rows found so
 *                far, no box), solved by EXLP;
 *   lower bound: phi(C)/2D(phi) for an exact point phi, with D(phi) = 2 max_tau phi(tau)
 *                computed exactly over every tripod by the same triangle search in integers.
 * The relaxation starts from the rows with nonzero GLPK dual multipliers (at most dim rows),
 * which certify the floating point optimum.  The first candidate phi is the floating point
 * optimum rounded to nearby rationals; later candidates are the EXLP vertices, with the tripods
 * they violate added as rows.  The answer is reported only when the two bounds agree.
 *
 * The LP is handed to SparseLP in standard form (rows are equalities with slack columns,
 * columns >= 0, minimize), which both the GLPK and EXLP back ends accept.
 */

#include <iostream>
#include <vector>
#include <string>
#include <set>
#include <algorithm>
#include <cstdlib>
#include <cstdio>
#include <cctype>
#include <cmath>
#include <ctime>
#include <gmp.h>
#include <glpk.h>

#include "../rational.h"
#include "../lp.h"
#include "../word.h"
#include "tripod.h"

namespace TRIPOD {

typedef long long i64;
typedef __int128 i128;

static const i64 PRIME = 2147483647LL;

/******************************************************************************/
/* Words.  Letter j < k is the generator 'a'+j, and letter j+k is its inverse ('A'+j). */
/******************************************************************************/

struct Space {
  int k, nl, ell;                       // rank, number of letters 2k, length
  std::vector<i64> pw;                  // powers of nl
  std::vector<std::vector<int> > words; // reduced words of length ell
  std::vector<int> code_index;          // code -> word index, or -1
  std::vector<int> rep, sgn;            // word index -> representative pair id, sign
  int num_reps;
  std::vector<int> col;                 // rep id -> free column, or -1 for a pivot
  std::vector<int> col_rep;             // free column -> rep id
  int dim;
  std::vector<std::vector<int> > legs;  // reduced words of length ell-1
  std::vector<int> leg_first;
  std::vector<std::vector<i64> > A, B;  // window codes: code(Xy window i) = A[i][x] + B[i][y]

  int inv(int l) const { return l < k ? l + k : l - k; }
  i64 code(const std::vector<int>& w) const {
    i64 c = 0;
    for (int q = (int)w.size() - 1; q >= 0; --q) c = c * nl + w[q];
    return c;
  }
};

static void enumerate_reduced(int k, int len, std::vector<std::vector<int> >& out) {
  out.clear();
  out.push_back(std::vector<int>());
  for (int step = 0; step < len; ++step) {
    std::vector<std::vector<int> > next;
    for (size_t i = 0; i < out.size(); ++i) {
      for (int l = 0; l < 2 * k; ++l) {
        if (!out[i].empty()) {
          int last = out[i].back();
          if (l == (last < k ? last + k : last - k)) continue;
        }
        std::vector<int> w = out[i];
        w.push_back(l);
        next.push_back(w);
      }
    }
    out.swap(next);
  }
}

static std::vector<int> inverse_word(const Space& S, const std::vector<int>& w) {
  std::vector<int> r(w.size());
  for (size_t i = 0; i < w.size(); ++i) r[w.size() - 1 - i] = S.inv(w[i]);
  return r;
}

static int letter_of(char c, int k) {
  if (c >= 'a' && c <= 'z') return c - 'a';
  return (c - 'A') + k;
}

/* Row-reduce the kernel (antisymmetrized coboundaries and homomorphisms) mod PRIME,
 * in rep coordinates, and record which reps are pivots. */
static void choose_gauge(Space& S, int verbose) {
  std::vector<std::vector<i64> > K;
  // coboundaries of words u of length ell-1:  sum_x C^{xu} - sum_x C^{ux}
  for (size_t u = 0; u < S.legs.size(); ++u) {
    std::vector<i64> row(S.num_reps, 0);
    const std::vector<int>& w = S.legs[u];
    for (int x = 0; x < S.nl; ++x) {
      if (x != S.inv(w[0])) {          // x u reduced
        std::vector<int> v(1, x);
        v.insert(v.end(), w.begin(), w.end());
        int wi = S.code_index[S.code(v)];
        row[S.rep[wi]] += S.sgn[wi];
      }
      if (x != S.inv(w.back())) {      // u x reduced
        std::vector<int> v(w);
        v.push_back(x);
        int wi = S.code_index[S.code(v)];
        row[S.rep[wi]] -= S.sgn[wi];
      }
    }
    K.push_back(row);
  }
  // homomorphisms h_g = C^g - C^G, padded on the right
  for (int g = 0; g < S.k; ++g) {
    std::vector<i64> row(S.num_reps, 0);
    for (size_t wi = 0; wi < S.words.size(); ++wi) {
      int f = S.words[wi][0];
      int s = (f == g) ? 1 : (f == g + S.k ? -1 : 0);
      if (s) row[S.rep[wi]] += S.sgn[wi] * s;
    }
    K.push_back(row);
  }
  for (size_t r = 0; r < K.size(); ++r)
    for (int c = 0; c < S.num_reps; ++c) K[r][c] = ((K[r][c] % PRIME) + PRIME) % PRIME;

  std::vector<bool> pivot(S.num_reps, false);
  size_t rank = 0;
  for (int c = 0; c < S.num_reps && rank < K.size(); ++c) {
    size_t p = rank;
    while (p < K.size() && K[p][c] == 0) ++p;
    if (p == K.size()) continue;
    std::swap(K[p], K[rank]);
    // modular inverse of the pivot
    i64 a = K[rank][c], e = PRIME - 2, invp = 1;
    while (e) { if (e & 1) invp = (invp * a) % PRIME; a = (a * a) % PRIME; e >>= 1; }
    for (int cc = c; cc < S.num_reps; ++cc) K[rank][cc] = (K[rank][cc] * invp) % PRIME;
    for (size_t r = rank + 1; r < K.size(); ++r) {
      i64 f = K[r][c];
      if (!f) continue;
      for (int cc = c; cc < S.num_reps; ++cc)
        K[r][cc] = ((K[r][cc] - f * K[rank][cc]) % PRIME + PRIME) % PRIME;
    }
    pivot[c] = true;
    ++rank;
  }
  S.col.assign(S.num_reps, -1);
  S.col_rep.clear();
  for (int c = 0; c < S.num_reps; ++c) {
    if (!pivot[c]) { S.col[c] = (int)S.col_rep.size(); S.col_rep.push_back(c); }
  }
  S.dim = (int)S.col_rep.size();
  // expected dimension: (N_ell - N_{ell-1})/2 + 1 - k
  i64 expected = ((i64)S.words.size() - (i64)S.legs.size()) / 2 + 1 - S.k;
  if (S.dim != expected) {
    std::cout << "Warning: gauge dimension " << S.dim << " differs from the expected " << expected << "\n";
  }
  if (verbose > 1) std::cout << "dim Q_" << S.ell << "/H^1 = " << S.dim << "\n";
}

static void build_space(Space& S, int k, int ell, int verbose) {
  S.k = k; S.nl = 2 * k; S.ell = ell;
  S.pw.assign(ell + 1, 1);
  for (int i = 1; i <= ell; ++i) S.pw[i] = S.pw[i - 1] * S.nl;
  if (S.pw[ell] > (1LL << 28)) {
    std::cout << "Length " << ell << " is too large for rank " << k << "\n";
    exit(1);
  }
  enumerate_reduced(k, ell, S.words);
  enumerate_reduced(k, ell - 1, S.legs);
  S.code_index.assign(S.pw[ell], -1);
  for (size_t i = 0; i < S.words.size(); ++i) S.code_index[S.code(S.words[i])] = (int)i;
  S.rep.assign(S.words.size(), -1);
  S.sgn.assign(S.words.size(), 0);
  S.num_reps = 0;
  for (size_t i = 0; i < S.words.size(); ++i) {
    if (S.rep[i] >= 0) continue;
    int j = S.code_index[S.code(inverse_word(S, S.words[i]))];
    S.rep[i] = S.num_reps; S.sgn[i] = 1;
    S.rep[j] = S.num_reps; S.sgn[j] = -1;
    ++S.num_reps;
  }
  S.leg_first.resize(S.legs.size());
  for (size_t x = 0; x < S.legs.size(); ++x) S.leg_first[x] = S.legs[x][0];
  // window codes: window i (i = 1..ell-1) of Xy is inv(prefix_i(x)) . prefix_{ell-i}(y)
  S.A.assign(ell, std::vector<i64>(S.legs.size(), 0));
  S.B.assign(ell, std::vector<i64>(S.legs.size(), 0));
  for (int i = 1; i <= ell - 1; ++i) {
    for (size_t x = 0; x < S.legs.size(); ++x) {
      std::vector<int> px(S.legs[x].begin(), S.legs[x].begin() + i);
      S.A[i][x] = S.code(inverse_word(S, px));
      std::vector<int> py(S.legs[x].begin(), S.legs[x].begin() + (ell - i));
      S.B[i][x] = S.pw[i] * S.code(py);
    }
  }
  choose_gauge(S, verbose);
}

/******************************************************************************/
/* Sparse rows over the free columns.                                         */
/******************************************************************************/

typedef std::vector<std::pair<int, int> > SparseRow;   // (free column, integer coefficient)

static void add_word_window(const Space& S, i64 code, int mult, std::vector<int>& dense) {
  int wi = S.code_index[code];
  if (wi < 0) { std::cout << "internal error: a window is not reduced\n"; exit(1); }
  int c = S.col[S.rep[wi]];
  if (c >= 0) dense[c] += mult * S.sgn[wi];
}

static SparseRow tripod_row(const Space& S, int x, int y, int z) {
  std::vector<int> dense(S.dim, 0);
  int p[3][2] = {{x, y}, {y, z}, {z, x}};
  for (int q = 0; q < 3; ++q)
    for (int i = 1; i <= S.ell - 1; ++i)
      add_word_window(S, S.A[i][p[q][0]] + S.B[i][p[q][1]], 1, dense);
  SparseRow r;
  for (int c = 0; c < S.dim; ++c) if (dense[c]) r.push_back(std::make_pair(c, dense[c]));
  return r;
}

/* Objective: phi(C) as a linear function of the free columns. */
static std::vector<int> chain_objective(const Space& S, const std::vector<std::vector<int> >& chain,
                                        const std::vector<int>& mult) {
  std::vector<int> dense(S.dim, 0);
  for (size_t g = 0; g < chain.size(); ++g) {
    const std::vector<int>& w = chain[g];
    int L = (int)w.size();
    for (int s = 0; s < L; ++s) {
      std::vector<int> win(S.ell);
      for (int q = 0; q < S.ell; ++q) win[q] = w[(s + q) % L];
      add_word_window(S, S.code(win), mult[g], dense);
    }
  }
  return dense;
}

/******************************************************************************/
/* Separation: heaviest triangles.  T is double (float phase) or i128 (exact). */
/******************************************************************************/

struct Cut { double viol; int x, y, z; };

static bool cut_cmp(const Cut& a, const Cut& b) { return a.viol > b.viol; }

template <class T>
static void find_cuts(const Space& S, const std::vector<T>& val, T neg_inf, T threshold,
                      std::vector<Cut>& cuts, T* best_out = NULL) {
  T best = neg_inf;
  int N = (int)S.legs.size();
  std::vector<T> W((size_t)N * N);
  for (int x = 0; x < N; ++x) {
    for (int y = 0; y < N; ++y) {
      if (S.leg_first[x] == S.leg_first[y]) { W[(size_t)x * N + y] = neg_inf; continue; }
      T s = 0;
      for (int i = 1; i <= S.ell - 1; ++i) s += val[S.A[i][x] + S.B[i][y]];
      W[(size_t)x * N + y] = s;
    }
  }
  std::vector<T> Mrow(N);
  std::vector<int> Zrow(N);
  std::set<i64> seen;
  for (int y = 0; y < N; ++y) {
    for (int x = 0; x < N; ++x) { Mrow[x] = neg_inf; Zrow[x] = -1; }
    for (int z = 0; z < N; ++z) {
      if (S.leg_first[z] == S.leg_first[y]) continue;
      T wyz = W[(size_t)y * N + z];
      const T* Wz = &W[(size_t)z * N];
      for (int x = 0; x < N; ++x) {
        T c = wyz + Wz[x];
        if (c > Mrow[x]) { Mrow[x] = c; Zrow[x] = z; }
      }
    }
    for (int x = 0; x < N; ++x) {
      if (S.leg_first[x] == S.leg_first[y] || Zrow[x] < 0) continue;
      T tot = W[(size_t)x * N + y] + Mrow[x];
      if (tot > best) best = tot;
      if (tot > threshold) {
        int z = Zrow[x];
        // canonical rotation of (x,y,z)
        int a = x, b = y, c = z;
        if (b < a && b < c) { a = y; b = z; c = x; }
        else if (c < a && c < b) { a = z; b = x; c = y; }
        i64 key = ((i64)a * N + b) * N + c;
        if (seen.count(key)) continue;
        seen.insert(key);
        Cut ct; ct.viol = (double)(tot - threshold); ct.x = a; ct.y = b; ct.z = c;
        cuts.push_back(ct);
      }
    }
  }
  std::sort(cuts.begin(), cuts.end(), cut_cmp);
  if (best_out) *best_out = best;
}


/******************************************************************************/
/* Exact evaluation of a rational point t (coordinates on the free columns).   */
/******************************************************************************/

/* Write t = T / L with integers T and L.  Returns false on overflow. */
static bool scale_to_integers(std::vector<Rational>& t, i64& Lv, std::vector<i64>& T) {
  mpz_t L, tmp;
  mpz_init_set_ui(L, 1); mpz_init(tmp);
  mpq_t q; mpq_init(q);
  for (size_t j = 0; j < t.size(); ++j) { t[j].get_mpq(q); mpz_lcm(L, L, mpq_denref(q)); }
  bool fits = mpz_fits_slong_p(L) != 0;
  T.assign(t.size(), 0);
  for (size_t j = 0; j < t.size() && fits; ++j) {
    t[j].get_mpq(q);
    mpz_divexact(tmp, L, mpq_denref(q));
    mpz_mul(tmp, tmp, mpq_numref(q));
    if (!mpz_fits_slong_p(tmp) || mpz_cmpabs_ui(tmp, 1UL << 40) > 0) fits = false;
    else T[j] = mpz_get_si(tmp);
  }
  if (fits && mpz_cmp_ui(L, 1UL << 40) > 0) fits = false;
  if (fits) Lv = mpz_get_si(L);
  mpz_clear(L); mpz_clear(tmp); mpq_clear(q);
  return fits;
}

static Rational rational_of(i64 n, i64 d) {
  mpq_t q; mpq_init(q);
  mpz_set_si(mpq_numref(q), n);
  mpz_set_si(mpq_denref(q), d);
  mpq_canonicalize(q);
  Rational r(q);
  mpq_clear(q);
  return r;
}

/* The best rational approximation to x with denominator at most maxden (continued fractions). */
static Rational round_rational(double x, i64 maxden) {
  if (x != x) return Rational(0);
  bool neg = x < 0;
  double a = neg ? -x : x;
  i64 p0 = 0, q0 = 1, p1 = 1, q1 = 0;   // convergents p/q
  double r = a;
  for (int it = 0; it < 64; ++it) {
    double fl = std::floor(r);
    if (fl > 9.0e15) break;
    i64 c = (i64)fl;
    if (q1 != 0 && c > (maxden - q0) / q1) {   // the next convergent would exceed maxden
      i64 k = (q1 == 0) ? 0 : (maxden - q0) / q1;  // best semiconvergent
      i64 ps = k * p1 + p0, qs = k * q1 + q0;
      if (qs > 0 && std::fabs((double)ps / qs - a) < std::fabs((double)p1 / q1 - a)) { p1 = ps; q1 = qs; }
      break;
    }
    i64 p2 = c * p1 + p0, q2 = c * q1 + q0;
    p0 = p1; q0 = q1; p1 = p2; q1 = q2;
    double frac = r - fl;
    if (frac < 1e-15 || std::fabs((double)p1 / q1 - a) < 1e-15 * (1 + a)) break;
    r = 1.0 / frac;
  }
  if (q1 == 0) return Rational(0);
  return rational_of(neg ? -p1 : p1, q1);
}

/* For a rational point t, compute exactly D(phi_t) = 2 max_tau phi_t(tau) and the ratio
 * phi_t(C)/2D(phi_t).  If cuts is given, also collect the tripods with 2 phi_t(tau) > 1.
 * Returns false if D <= 0 or the numbers are too large for the integer arithmetic. */
static bool exact_ratio(const Space& S, const std::vector<int>& obj, std::vector<Rational>& t,
                        Rational& ratio, Rational& D, std::vector<Cut>* cuts) {
  i64 Lv;
  std::vector<i64> T;
  if (!scale_to_integers(t, Lv, T)) return false;
  std::vector<i128> val(S.pw[S.ell], 0);
  for (size_t wi = 0; wi < S.words.size(); ++wi) {
    int c = S.col[S.rep[wi]];
    if (c >= 0) val[S.code(S.words[wi])] = (i128)S.sgn[wi] * (i128)T[c];
  }
  // tot = L phi(tau).  A violation is 2 tot > L, which for integers is tot > floor(L/2).
  i128 neg_inf = -((i128)1 << 120);
  std::vector<Cut> local;
  i128 best;
  find_cuts<i128>(S, val, neg_inf, (i128)(Lv / 2), cuts ? *cuts : local, &best);
  if (best <= 0) return false;
  i128 cv = 0;
  for (int j = 0; j < S.dim; ++j) cv += (i128)obj[j] * (i128)T[j];   // L phi_t(C)
  if (best > ((i128)1 << 62) || cv > ((i128)1 << 62) || cv < -((i128)1 << 62)) return false;
  D = rational_of((i64)(2 * best), Lv);                               // D = 2 best / L
  ratio = rational_of((i64)cv, (i64)(4 * best));                      // (cv/L) / (2 D)
  return true;
}

/******************************************************************************/
/* Exact linear algebra: LU factorization mod p and p-adic lifting (Dixon).   */
/******************************************************************************/

typedef unsigned long long u64;

// GMP integers and rationals that can live in std::vector
struct Mpz {
  mpz_t v;
  Mpz() { mpz_init(v); }
  Mpz(const Mpz& o) { mpz_init_set(v, o.v); }
  Mpz& operator=(const Mpz& o) { mpz_set(v, o.v); return *this; }
  ~Mpz() { mpz_clear(v); }
};
struct Mpq {
  mpq_t v;
  Mpq() { mpq_init(v); }
  Mpq(const Mpq& o) { mpq_init(v); mpq_set(v, o.v); }
  Mpq& operator=(const Mpq& o) { mpq_set(v, o.v); return *this; }
  ~Mpq() { mpq_clear(v); }
};

static u64 powmod(u64 a, u64 e, u64 p) {
  u64 r = 1;
  a %= p;
  while (e) { if (e & 1) r = (r * a) % p; a = (a * a) % p; e >>= 1; }
  return r;
}

// deterministic Miller-Rabin for n < 2^32
static bool is_prime_u32(u64 n) {
  if (n < 2) return false;
  static const u64 small[4] = {2, 3, 5, 7};
  for (int i = 0; i < 4; ++i) { if (n == small[i]) return true; if (n % small[i] == 0) return false; }
  u64 d = n - 1; int r = 0;
  while ((d & 1) == 0) { d >>= 1; ++r; }
  for (int i = 0; i < 4; ++i) {
    u64 x = powmod(small[i], d, n);
    if (x == 1 || x == n - 1) continue;
    bool comp = true;
    for (int k = 1; k < r; ++k) { x = (x * x) % n; if (x == n - 1) { comp = false; break; } }
    if (comp) return false;
  }
  return true;
}

// the k-th prime below 2^31 (k = 0, 1, ...)
static u64 lifting_prime(int k) {
  u64 n = 2147483647ULL;
  int found = -1;
  for (;; --n) if (is_prime_u32(n) && ++found == k) return n;
}

/* Dense LU factorization mod p with row pivoting: row k of L U is row perm[k] of A.  L is unit
   lower triangular and stored below the diagonal.  Returns false if A is singular mod p. */
struct ModLU {
  int m;
  u64 p;
  std::vector<u64> a;
  std::vector<int> perm;
  std::vector<u64> dinv;
};

static bool mod_lu(const std::vector<SparseRow>& rows, int m, u64 p, ModLU& F) {
  F.m = m; F.p = p;
  F.a.assign((size_t)m * m, 0);
  F.perm.resize(m);
  F.dinv.assign(m, 0);
  for (int i = 0; i < m; ++i) {
    F.perm[i] = i;
    for (size_t e = 0; e < rows[i].size(); ++e) {
      i64 c = rows[i][e].second % (i64)p;
      if (c < 0) c += (i64)p;
      F.a[(size_t)i * m + rows[i][e].first] = (u64)c;
    }
  }
  for (int k = 0; k < m; ++k) {
    int piv = -1;
    for (int i = k; i < m; ++i) if (F.a[(size_t)i * m + k]) { piv = i; break; }
    if (piv < 0) return false;
    if (piv != k) {
      std::swap_ranges(F.a.begin() + (size_t)piv * m, F.a.begin() + (size_t)(piv + 1) * m, F.a.begin() + (size_t)k * m);
      std::swap(F.perm[piv], F.perm[k]);
    }
    u64* rk = &F.a[(size_t)k * m];
    F.dinv[k] = powmod(rk[k], p - 2, p);
    for (int i = k + 1; i < m; ++i) {
      u64* ri = &F.a[(size_t)i * m];
      if (!ri[k]) continue;
      u64 f = (ri[k] * F.dinv[k]) % p;
      ri[k] = f;
      u64 nf = p - f;
      for (int j = k + 1; j < m; ++j) if (rk[j]) ri[j] = (ri[j] + nf * rk[j]) % p;
    }
  }
  return true;
}

static void mod_solve(const ModLU& F, const std::vector<u64>& b, std::vector<u64>& x) {
  int m = F.m;
  u64 p = F.p;
  x.resize(m);
  for (int k = 0; k < m; ++k) x[k] = b[F.perm[k]];
  for (int i = 0; i < m; ++i) {
    const u64* ri = &F.a[(size_t)i * m];
    u64 s = x[i];
    for (int j = 0; j < i; ++j) if (ri[j]) s = (s + (p - ri[j]) * x[j]) % p;
    x[i] = s;
  }
  for (int i = m - 1; i >= 0; --i) {
    const u64* ri = &F.a[(size_t)i * m];
    u64 s = x[i];
    for (int j = i + 1; j < m; ++j) if (ri[j]) s = (s + (p - ri[j]) * x[j]) % p;
    x[i] = (s * F.dinv[i]) % p;
  }
}

/* Rational reconstruction (Wang): find n/d = a mod N with |n|, d <= bound and gcd(n, d) = 1. */
static bool wang(const mpz_t a, const mpz_t N, const mpz_t bound, mpz_t num, mpz_t den) {
  mpz_t r0, r1, s0, s1, q, tmp;
  mpz_init_set(r0, N); mpz_init(r1); mpz_mod(r1, a, N);
  mpz_init_set_ui(s0, 0); mpz_init_set_ui(s1, 1);
  mpz_init(q); mpz_init(tmp);
  while (mpz_cmp(r1, bound) > 0) {         // invariant: r_i = s_i a mod N
    mpz_fdiv_q(q, r0, r1);
    mpz_mul(tmp, q, r1); mpz_sub(tmp, r0, tmp); mpz_swap(r0, r1); mpz_swap(r1, tmp);
    mpz_mul(tmp, q, s1); mpz_sub(tmp, s0, tmp); mpz_swap(s0, s1); mpz_swap(s1, tmp);
  }
  mpz_set(num, r1);
  mpz_set(den, s1);
  if (mpz_sgn(den) < 0) { mpz_neg(num, num); mpz_neg(den, den); }
  bool ok = mpz_sgn(den) != 0 && mpz_cmp(den, bound) <= 0;
  if (ok) { mpz_gcd(tmp, num, den); ok = (mpz_cmp_ui(tmp, 1) == 0); }
  mpz_clear(r0); mpz_clear(r1); mpz_clear(s0); mpz_clear(s1); mpz_clear(q); mpz_clear(tmp);
  return ok;
}

/* Try to reconstruct x from X = A^{-1} b mod N, and verify A x = b exactly. */
static bool reconstruct_and_verify(const std::vector<SparseRow>& rows, const std::vector<Mpz>& X,
                                   const mpz_t N, const std::vector<i64>& b, std::vector<Mpq>& x) {
  int m = (int)X.size();
  Mpz bound, half;
  mpz_fdiv_q_2exp(half.v, N, 1);
  mpz_sqrt(bound.v, half.v);
  std::vector<Mpz> num(m), den(m);
  for (int j = 0; j < m; ++j) if (!wang(X[j].v, N, bound.v, num[j].v, den[j].v)) return false;
  Mpz L, q, s, rhs;
  mpz_set_ui(L.v, 1);
  for (int j = 0; j < m; ++j) mpz_lcm(L.v, L.v, den[j].v);
  std::vector<Mpz> Xn(m);
  for (int j = 0; j < m; ++j) { mpz_divexact(q.v, L.v, den[j].v); mpz_mul(Xn[j].v, num[j].v, q.v); }
  for (int i = 0; i < m; ++i) {
    mpz_set_ui(s.v, 0);
    for (size_t e = 0; e < rows[i].size(); ++e) {
      i64 c = rows[i][e].second;
      if (c >= 0) mpz_addmul_ui(s.v, Xn[rows[i][e].first].v, (unsigned long)c);
      else mpz_submul_ui(s.v, Xn[rows[i][e].first].v, (unsigned long)(-c));
    }
    mpz_set_si(rhs.v, (long)b[i]);
    mpz_mul(rhs.v, rhs.v, L.v);
    if (mpz_cmp(s.v, rhs.v) != 0) return false;
  }
  x.assign(m, Mpq());
  for (int j = 0; j < m; ++j) {
    mpz_set(mpq_numref(x[j].v), num[j].v);
    mpz_set(mpq_denref(x[j].v), den[j].v);
    mpq_canonicalize(x[j].v);
  }
  return true;
}

/* Solve A x = b exactly over Q, where A is an m x m integer matrix (sparse rows) that is
   nonsingular mod the prime of F, and b is an integer vector.  Dixon's p-adic lifting: the
   digits of A^{-1} b in base p come from repeated solves mod p, and x is recovered by rational
   reconstruction once p^k is large enough.  The Hadamard bound limits the number of steps. */
static bool dixon_solve(const std::vector<SparseRow>& rows, const ModLU& F, const std::vector<i64>& b,
                        std::vector<Mpq>& x) {
  int m = F.m;
  u64 p = F.p;
  double log2bound = 0;
  for (int i = 0; i < m; ++i) {
    double s = (double)b[i] * (double)b[i];
    for (size_t e = 0; e < rows[i].size(); ++e) s += (double)rows[i][e].second * rows[i][e].second;
    if (s > 0) log2bound += 0.5 * std::log2(s);
  }
  int maxsteps = (int)std::ceil((2 * log2bound + 2) / std::log2((double)p)) + 2;
  std::vector<Mpz> r(m), X(m);
  for (int i = 0; i < m; ++i) mpz_set_si(r[i].v, (long)b[i]);
  Mpz pk;
  mpz_set_ui(pk.v, 1);
  std::vector<u64> rm(m), xi;
  int next_try = 4;
  for (int step = 1; step <= maxsteps; ++step) {
    for (int i = 0; i < m; ++i) rm[i] = mpz_fdiv_ui(r[i].v, (unsigned long)p);
    mod_solve(F, rm, xi);
    for (int i = 0; i < m; ++i) {
      i64 acc = 0;
      for (size_t e = 0; e < rows[i].size(); ++e) acc += (i64)rows[i][e].second * (i64)xi[rows[i][e].first];
      if (acc >= 0) mpz_sub_ui(r[i].v, r[i].v, (unsigned long)acc);
      else mpz_add_ui(r[i].v, r[i].v, (unsigned long)(-acc));
      mpz_divexact_ui(r[i].v, r[i].v, (unsigned long)p);
    }
    for (int j = 0; j < m; ++j) mpz_addmul_ui(X[j].v, pk.v, (unsigned long)xi[j]);
    mpz_mul_ui(pk.v, pk.v, (unsigned long)p);
    if (step == next_try || step == maxsteps) {
      next_try *= 2;
      if (reconstruct_and_verify(rows, X, pk.v, b, x)) return true;
    }
  }
  return false;
}

/* Check exactly that 2 phi_t(tau) <= 1 for every tripod tau, for an exact point t with arbitrary
   denominators.  Doubles screen all tripods; the rounding error of the screen is bounded
   rigorously, and every tripod within that margin of the bound is evaluated exactly.  Exactly
   violated tripods are returned in viol. */
static bool exact_feasible(const Space& S, const std::vector<Mpq>& t, std::vector<Cut>& viol) {
  int N = (int)S.legs.size();
  Mpz L, q;
  mpz_set_ui(L.v, 1);
  for (int j = 0; j < S.dim; ++j) mpz_lcm(L.v, L.v, mpq_denref(t[j].v));
  std::vector<Mpz> T(S.dim);
  std::vector<double> td(S.dim);
  double maxabs = 0;
  for (int j = 0; j < S.dim; ++j) {
    mpz_divexact(q.v, L.v, mpq_denref(t[j].v));
    mpz_mul(T[j].v, mpq_numref(t[j].v), q.v);
    td[j] = mpq_get_d(t[j].v);
    maxabs = std::max(maxabs, std::fabs(td[j]));
  }
  std::vector<double> val(S.pw[S.ell], 0.0);
  std::vector<int> wcol(S.pw[S.ell], -1), wsgn(S.pw[S.ell], 0);
  for (size_t wi = 0; wi < S.words.size(); ++wi) {
    int c = S.col[S.rep[wi]];
    i64 code = S.code(S.words[wi]);
    if (c >= 0) { val[code] = S.sgn[wi] * td[c]; wcol[code] = c; wsgn[code] = S.sgn[wi]; }
  }
  const double neg_inf = -1e300;
  std::vector<double> W((size_t)N * N);
  for (int x = 0; x < N; ++x)
    for (int y = 0; y < N; ++y) {
      if (S.leg_first[x] == S.leg_first[y]) { W[(size_t)x * N + y] = neg_inf; continue; }
      double s = 0;
      for (int i = 1; i <= S.ell - 1; ++i) s += val[S.A[i][x] + S.B[i][y]];
      W[(size_t)x * N + y] = s;
    }
  // a triangle is a sum of 3(ell-1) terms; bound the error of rounding and of summation
  double k3 = 3.0 * (S.ell - 1);
  double eps = 2.0 * (k3 + k3 * k3) * maxabs * 2.220446049250313e-16 + 1e-300;
  double thr = 0.5 - std::max(1e-9, 1000.0 * eps);
  std::set<i64> seen;
  Mpz sum, twice;
  std::vector<double> Mrow(N);
  for (int y = 0; y < N; ++y) {
    for (int x = 0; x < N; ++x) Mrow[x] = neg_inf;
    for (int z = 0; z < N; ++z) {
      if (S.leg_first[z] == S.leg_first[y]) continue;
      double wyz = W[(size_t)y * N + z];
      const double* Wz = &W[(size_t)z * N];
      for (int x = 0; x < N; ++x) { double c = wyz + Wz[x]; if (c > Mrow[x]) Mrow[x] = c; }
    }
    for (int x = 0; x < N; ++x) {
      if (S.leg_first[x] == S.leg_first[y]) continue;
      double wxy = W[(size_t)x * N + y];
      if (wxy + Mrow[x] <= thr) continue;
      for (int z = 0; z < N; ++z) {
        if (S.leg_first[z] == S.leg_first[y] || S.leg_first[z] == S.leg_first[x]) continue;
        if (wxy + W[(size_t)y * N + z] + W[(size_t)z * N + x] <= thr) continue;
        // exact value: sum over the windows of Xy, Yz, Zx
        mpz_set_ui(sum.v, 0);
        int pr[3][2] = {{x, y}, {y, z}, {z, x}};
        for (int qq = 0; qq < 3; ++qq)
          for (int i = 1; i <= S.ell - 1; ++i) {
            i64 code = S.A[i][pr[qq][0]] + S.B[i][pr[qq][1]];
            int c = wcol[code];
            if (c < 0) continue;
            if (wsgn[code] > 0) mpz_add(sum.v, sum.v, T[c].v); else mpz_sub(sum.v, sum.v, T[c].v);
          }
        mpz_mul_2exp(twice.v, sum.v, 1);
        if (mpz_cmp(twice.v, L.v) > 0) {
          int a = x, b = y, c = z;
          if (b < a && b < c) { a = y; b = z; c = x; }
          else if (c < a && c < b) { a = z; b = x; c = y; }
          i64 key = ((i64)a * N + b) * N + c;
          if (seen.count(key)) continue;
          seen.insert(key);
          Cut ct; ct.viol = 0; ct.x = a; ct.y = b; ct.z = c;
          viol.push_back(ct);
        }
      }
    }
  }
  return viol.empty();
}

/******************************************************************************/
/* The restricted LP.                                                         */
/* columns: t+_j (j < dim), t-_j (dim + j), slack of row r (2 dim + r),        */
/* slack of the box row (2 dim + R).  Rows: tripod rows, then the box row.     */
/******************************************************************************/

static SparseLPSolveCode solve_restricted(const Space& S, const std::vector<int>& obj,
                                          const std::vector<SparseRow>& rows, int M,
                                          SparseLPSolver solver, int lp_verbose,
                                          std::vector<double>& td, std::vector<Rational>& tq,
                                          double& box_slack_d, Rational& box_slack_q,
                                          bool use_box, std::vector<double>* duals = NULL) {
  int R = (int)rows.size();
  int nc = 2 * S.dim + R + (use_box ? 1 : 0), nr = R + (use_box ? 1 : 0);
  SparseLP LP(solver, nr, nc);
  for (int r = 0; r < R; ++r) {
    for (size_t e = 0; e < rows[r].size(); ++e) {
      int c = rows[r][e].first, a = rows[r][e].second;
      LP.add_entry(r, c, 2 * a);
      LP.add_entry(r, S.dim + c, -2 * a);
    }
    LP.add_entry(r, 2 * S.dim + r, 1);
    LP.set_RHS(r, 1);
    LP.set_equality_type(r, EQ);
  }
  if (use_box) {
    for (int j = 0; j < 2 * S.dim; ++j) LP.add_entry(R, j, 1);
    LP.add_entry(R, 2 * S.dim + R, 1);
    LP.set_RHS(R, M);
    LP.set_equality_type(R, EQ);
  }
  for (int j = 0; j < S.dim; ++j) {
    if (obj[j]) { LP.set_obj(j, -obj[j]); LP.set_obj(S.dim + j, obj[j]); }
  }
  SparseLPSolveCode code = LP.solve(lp_verbose);
  if (code != LP_OPTIMAL) return code;
  if (solver == EXLP) {
    std::vector<Rational> x;
    LP.get_soln_vector(x);
    tq.resize(S.dim);
    for (int j = 0; j < S.dim; ++j) tq[j] = x[j] - x[S.dim + j];
    if (use_box) box_slack_q = x[2 * S.dim + R];
  } else {
    std::vector<double> x;
    LP.get_soln_vector(x);
    td.resize(S.dim);
    for (int j = 0; j < S.dim; ++j) td[j] = x[j] - x[S.dim + j];
    if (use_box) box_slack_d = x[2 * S.dim + R];
    if (duals) LP.get_dual_vector(*duals);
  }
  return code;
}

static double row_value(const SparseRow& r, const std::vector<double>& t) {
  double s = 0;
  for (size_t e = 0; e < r.size(); ++e) s += 2.0 * r[e].second * t[r[e].first];
  return s;
}

/******************************************************************************/

/* Certify the current GLPK basis.  When every coordinate column is basic, the dim tripod rows at
   their bound form a nonsingular square integer system A.  Solve A t = 1 and A^T y = c exactly by
   p-adic lifting.  If y >= 0 and t satisfies every tripod constraint exactly, then t is optimal:
   for every feasible t', c.t' = y.(A t') <= sum y = c.t.  Exactly violated tripods are returned. */
enum BasisCert { BC_CERTIFIED, BC_NEG_DUAL, BC_VIOLATED, BC_OTHER };

static BasisCert certify_basis(const Space& S, glp_prob* glp, const std::vector<std::vector<int> >& tri,
                               const std::vector<int>& obj, std::vector<Rational>& t_out, Rational& value,
                               std::vector<Cut>& viol, std::string& why) {
  for (int j = 0; j < S.dim; ++j)
    if (glp_get_col_stat(glp, j + 1) != GLP_BS) { why = "a coordinate column is not basic"; return BC_OTHER; }
  std::vector<int> active;
  for (size_t r = 0; r < tri.size(); ++r) if (glp_get_row_stat(glp, (int)r + 1) != GLP_BS) active.push_back((int)r);
  if ((int)active.size() != S.dim) { why = "the basis is not of the expected form"; return BC_OTHER; }
  std::vector<SparseRow> A(S.dim), AT(S.dim);
  for (int i = 0; i < S.dim; ++i) {
    A[i] = tripod_row(S, tri[active[i]][0], tri[active[i]][1], tri[active[i]][2]);
    for (size_t e = 0; e < A[i].size(); ++e) A[i][e].second *= 2;
  }
  for (int i = 0; i < S.dim; ++i)
    for (size_t e = 0; e < A[i].size(); ++e) AT[A[i][e].first].push_back(std::make_pair(i, A[i][e].second));
  ModLU F, FT;
  bool fact = false;
  for (int k = 0; k < 3 && !fact; ++k) {
    u64 p = lifting_prime(k);
    fact = mod_lu(A, S.dim, p, F) && mod_lu(AT, S.dim, p, FT);
  }
  if (!fact) { why = "the active rows are singular mod p"; return BC_OTHER; }
  std::vector<i64> ones(S.dim, 1), cvec(obj.begin(), obj.end());
  std::vector<Mpq> t_ex, y_ex;
  if (!dixon_solve(A, F, ones, t_ex)) { why = "lifting the primal failed"; return BC_OTHER; }
  if (!dixon_solve(AT, FT, cvec, y_ex)) { why = "lifting the dual failed"; return BC_OTHER; }
  for (int i = 0; i < S.dim; ++i)
    if (mpq_sgn(y_ex[i].v) < 0) { why = "a dual multiplier is negative"; return BC_NEG_DUAL; }
  if (!exact_feasible(S, t_ex, viol)) { why = "the primal point violates a tripod"; return BC_VIOLATED; }
  mpq_t ct, ys, tmp;
  mpq_init(ct); mpq_init(ys); mpq_init(tmp);
  for (int j = 0; j < S.dim; ++j) {
    if (!obj[j]) continue;
    mpq_set_si(tmp, obj[j], 1);
    mpq_mul(tmp, tmp, t_ex[j].v);
    mpq_add(ct, ct, tmp);
  }
  for (int i = 0; i < S.dim; ++i) mpq_add(ys, ys, y_ex[i].v);
  bool eq = mpq_equal(ct, ys) != 0;
  if (eq) {
    Rational v(ct);
    value = v / 2;
    t_out.assign(S.dim, Rational(0));
    for (int j = 0; j < S.dim; ++j) t_out[j] = Rational(t_ex[j].v);
  }
  mpq_clear(ct); mpq_clear(ys); mpq_clear(tmp);
  if (!eq) { why = "c.t differs from the sum of the duals"; return BC_OTHER; }
  return BC_CERTIFIED;
}

static void usage() {
  std::cout << "usage: ./scallop -tripod [-h] [-v[n]] [-V] [-f] [-M<box>] [-K<cuts>] <length> <chain>\n";
  std::cout << "\tcomputes sup phi(C)/2D(phi) over counting quasimorphisms phi of length <= <length>\n";
  std::cout << "\t<chain> is a list of words, each with an optional integer weight, e.g. abAB 2aaBB\n";
  std::cout << "\t-v[n]: verbosity (0 the value alone, 1 default, 2 progress, 3 print the extremal phi)\n";
  std::cout << "\t-V: verbose LP output\n";
  std::cout << "\t-f: floating point only (skip the exact certification)\n";
  std::cout << "\t-M<box>: initial l1 box for the coefficients (default 1000)\n";
  std::cout << "\t-K<cuts>: maximum number of tripods added per round\n";
  std::cout << "\tMethod: the tripod lemma D(phi) = 2 max phi(tripod), with constraint generation.\n";
}

int tripod(int argc, char* argv[]) {
  int verbose = 1, lp_verbose = 0;
  bool float_only = false;
  int M = 1000, K = -1;
  int a = 0;
  if (argc < 1 || std::string(argv[0]) == "-h") { usage(); return 0; }
  while (a < argc && argv[a][0] == '-') {
    std::string s(argv[a]);
    if (s == "-h") { usage(); return 0; }
    else if (s[1] == 'v') verbose = (s.size() > 2 ? atoi(s.c_str() + 2) : 2);
    else if (s[1] == 'V') lp_verbose = 1;
    else if (s[1] == 'f') float_only = true;
    else if (s[1] == 'M') M = atoi(s.c_str() + 2);
    else if (s[1] == 'K') K = atoi(s.c_str() + 2);
    else { std::cout << "Unknown option " << s << "\n"; usage(); return 1; }
    ++a;
  }
  if (argc - a < 2) { usage(); return 1; }
  int ell = atoi(argv[a]);
  ++a;
  if (ell < 2) { std::cout << "The length must be at least 2\n"; return 1; }

  // read the chain
  std::vector<std::string> wstr;
  std::vector<int> mult;
  int k = 2;
  for (; a < argc; ++a) {
    std::string s(argv[a]);
    size_t p = 0;
    while (p < s.size() && isdigit(s[p])) ++p;
    int m = (p > 0 ? atoi(s.substr(0, p).c_str()) : 1);
    std::string w = s.substr(p);
    red(w);
    cyc_red(w);
    if (w.empty()) continue;
    for (size_t i = 0; i < w.size(); ++i) k = std::max(k, (int)(tolower(w[i]) - 'a') + 1);
    wstr.push_back(w);
    mult.push_back(m);
  }
  if (wstr.empty()) { std::cout << "Empty chain\n"; return 1; }
  std::vector<i64> hom(k, 0);
  for (size_t g = 0; g < wstr.size(); ++g)
    for (size_t i = 0; i < wstr[g].size(); ++i) {
      char c = wstr[g][i];
      if (islower(c)) hom[c - 'a'] += mult[g]; else hom[tolower(c) - 'a'] -= mult[g];
    }
  for (int g = 0; g < k; ++g) if (hom[g]) {
    std::cout << "The chain is not homologically trivial\n";
    return 1;
  }

  clock_t t0 = clock();
  Space S;
  build_space(S, k, ell, verbose);
  std::vector<std::vector<int> > chain(wstr.size());
  for (size_t g = 0; g < wstr.size(); ++g)
    for (size_t i = 0; i < wstr[g].size(); ++i) chain[g].push_back(letter_of(wstr[g][i], k));
  std::vector<int> obj = chain_objective(S, chain, mult);
  if (K < 0) K = std::max(50, S.dim / 2);
  bool zero_obj = true;
  for (int j = 0; j < S.dim; ++j) if (obj[j]) zero_obj = false;
  if (zero_obj) {
    // phi(C) = 0 for every phi in Q_ell: C is invisible to counting quasimorphisms of length ell
    if (verbose > 0) std::cout << "sup_{Q_" << ell << "} phi(C)/2D(phi) = 0 = 0 (C vanishes on Q_" << ell << ")\n";
    else std::cout << 0 << "\n";
    return 0;
  }
  if (verbose > 1) std::cout << "rank " << k << ", " << S.legs.size() << " legs, dim " << S.dim << "\n";

  std::vector<std::vector<int> > tri;   // tripods in the current LP
  std::set<i64> tri_set;
  i64 NL = (i64)S.legs.size();
  std::vector<double> td;
  std::vector<Rational> tq;
  double box_d = 0;
  Rational box_q;
  int rounds = 0;
  const double tol = 1e-7;
  std::vector<double> duals;   // GLPK row duals of the last floating point solve
  int cert_rounds = 0;          // times the exact check sent new tripods back to the LP

  /* The floating point phase keeps one GLPK problem alive.  Columns are the free coordinates
     t_j, with the box |t_j| <= M as bounds; there is one row 2 phi(tau) <= 1 per tripod.  New
     cuts are appended as rows, which keeps the previous basis dual feasible, and the dual
     simplex resumes from it. */
  glp_prob* glp = glp_create_prob();
  glp_set_obj_dir(glp, GLP_MAX);
  glp_add_cols(glp, S.dim);
  for (int j = 0; j < S.dim; ++j) {
    glp_set_col_bnds(glp, j + 1, GLP_DB, -(double)M, (double)M);
    glp_set_obj_coef(glp, j + 1, (double)obj[j]);
  }
  glp_smcp parm;
  glp_init_smcp(&parm);
  parm.msg_lev = lp_verbose ? GLP_MSG_ON : GLP_MSG_OFF;
  parm.presolve = GLP_OFF;
  parm.meth = GLP_DUALP;
  std::vector<int> ind(S.dim + 1);
  std::vector<double> coef(S.dim + 1);

  while (true) {   // restart point if the box turns out to be too small
    /* floating point phase */
    while (true) {
      int ret = glp_simplex(glp, &parm);
      if (ret != 0 || glp_get_status(glp) != GLP_OPT) {
        // recover from a numerical failure: a fresh basis and the primal simplex
        glp_adv_basis(glp, 0);
        glp_smcp p2 = parm;
        p2.meth = GLP_PRIMAL;
        ret = glp_simplex(glp, &p2);
        if (ret != 0 || glp_get_status(glp) != GLP_OPT) {
          std::cout << "LP error (GLPK): return " << ret << ", status " << glp_get_status(glp) << "\n";
          return 1;
        }
      }
      ++rounds;
      td.resize(S.dim);
      for (int j = 0; j < S.dim; ++j) td[j] = glp_get_col_prim(glp, j + 1);
      // separation
      std::vector<double> val(S.pw[ell], 0.0);
      for (size_t wi = 0; wi < S.words.size(); ++wi) {
        int c = S.col[S.rep[wi]];
        if (c >= 0) val[S.code(S.words[wi])] = S.sgn[wi] * td[c];
      }
      std::vector<Cut> cuts;
      find_cuts<double>(S, val, -1e300, 0.5 + tol, cuts);
      if (verbose > 1)
        std::cout << "round " << rounds << ": " << tri.size() << " tripods, value " << glp_get_obj_val(glp) / 2
                  << ", " << cuts.size() << " violated, " << (double)(clock() - t0) / CLOCKS_PER_SEC
                  << " s" << std::endl;
      if (cuts.empty()) break;
      // drop rows that are inactive and far from tight, if the LP has become large.  Deleting
      // rows whose auxiliary variable is basic keeps the basis valid.
      if ((int)tri.size() > 20 * S.dim) {
        std::vector<int> del(1, 0);
        std::vector<std::vector<int> > keep;
        std::set<i64> keep_set;
        for (size_t r = 0; r < tri.size(); ++r) {
          if (glp_get_row_stat(glp, (int)r + 1) == GLP_BS && glp_get_row_prim(glp, (int)r + 1) < 0.5) {
            del.push_back((int)r + 1);
          } else {
            keep.push_back(tri[r]);
            keep_set.insert((tri[r][0] * NL + tri[r][1]) * NL + tri[r][2]);
          }
        }
        if (del.size() > 1) glp_del_rows(glp, (int)del.size() - 1, &del[0]);
        tri.swap(keep);
        tri_set.swap(keep_set);
      }
      int added = 0;
      for (size_t c = 0; c < cuts.size() && added < K; ++c) {
        i64 key = (cuts[c].x * NL + cuts[c].y) * NL + cuts[c].z;
        if (tri_set.count(key)) continue;
        tri_set.insert(key);
        std::vector<int> t3(3); t3[0] = cuts[c].x; t3[1] = cuts[c].y; t3[2] = cuts[c].z;
        tri.push_back(t3);
        SparseRow row = tripod_row(S, t3[0], t3[1], t3[2]);
        int i = glp_add_rows(glp, 1);
        for (size_t e = 0; e < row.size(); ++e) { ind[e + 1] = row[e].first + 1; coef[e + 1] = 2.0 * row[e].second; }
        glp_set_mat_row(glp, i, (int)row.size(), &ind[0], &coef[0]);
        glp_set_row_bnds(glp, i, GLP_UP, 0.0, 1.0);
        ++added;
      }
      if (added == 0) break;   // only rows already present, violated within GLPK's tolerance
    }
    duals.resize(tri.size());
    for (size_t r = 0; r < tri.size(); ++r) duals[r] = glp_get_row_dual(glp, (int)r + 1);
    bool float_box_tight = false;
    for (int j = 0; j < S.dim; ++j) if (td[j] > M * (1 - 1e-9) || td[j] < -M * (1 - 1e-9)) float_box_tight = true;
    double fval = 0;
    for (int j = 0; j < S.dim; ++j) fval += obj[j] * td[j];
    if (float_only) {
      if (float_box_tight) std::cout << "(warning: the box is tight; the value may be too large)\n";
      std::cout << "sup_{Q_" << ell << "} phi(C)/2D(phi) = " << fval / 2 << " (floating point)\n";
      break;
    }

    /* Exact phase.  First the final basis is certified directly; failing that, upper bound: an
       exact dual certificate or the exact optimum of a relaxation (a subset of the tripod rows,
       no box), solved by EXLP; lower bound: phi(C)/2D(phi) for an exact point phi, with D(phi)
       computed exactly over all tripods.  Stop when the bounds agree. */
    double t_float = (double)(clock() - t0) / CLOCKS_PER_SEC;
    if (verbose > 1) std::cout << "floating point phase done: " << t_float << " s" << std::endl;
    Rational LB(0), UB(0), Dbest(1);
    bool have_lb = false, have_ub = false;
    std::vector<Rational> best_t;

    /* First, certify the final GLPK basis directly (see certify_basis).  A floating point
       optimal basis may be slightly off: if a dual multiplier is negative, repair the basis with
       GLPK's exact simplex and try again; if the exact point violates tripods that are not yet
       rows, add them and resume the floating point loop. */
    bool basis_certified = false;
    {
      std::vector<Rational> tb;
      Rational vb;
      std::vector<Cut> viol;
      std::string why;
      BasisCert bc = certify_basis(S, glp, tri, obj, tb, vb, viol, why);
      if (verbose > 1)
        std::cout << "final basis, exact by p-adic lifting: " << (bc == BC_CERTIFIED ? std::string("certified") : "not certified (" + why + ")")
                  << ", " << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
      bool exact_done = false;
      if (bc == BC_NEG_DUAL) {
        glp_smcp xparm;
        glp_init_smcp(&xparm);
        xparm.msg_lev = lp_verbose ? GLP_MSG_ON : GLP_MSG_OFF;
        int xret = glp_exact(glp, &xparm);
        exact_done = true;
        if (xret == 0 && glp_get_status(glp) == GLP_OPT) {
          for (int j = 0; j < S.dim; ++j) td[j] = glp_get_col_prim(glp, j + 1);
          for (size_t r = 0; r < tri.size(); ++r) duals[r] = glp_get_row_dual(glp, (int)r + 1);
          viol.clear();
          bc = certify_basis(S, glp, tri, obj, tb, vb, viol, why);
        }
        if (verbose > 1)
          std::cout << "after GLPK's exact simplex: " << (bc == BC_CERTIFIED ? std::string("certified") : "not certified (" + why + ")")
                    << ", " << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
      }
      if (bc == BC_VIOLATED && cert_rounds < 50) {
        ++cert_rounds;
        int added = 0;
        for (size_t c = 0; c < viol.size() && added < K; ++c) {
          i64 key = (viol[c].x * NL + viol[c].y) * NL + viol[c].z;
          if (tri_set.count(key)) continue;
          tri_set.insert(key);
          std::vector<int> t3(3); t3[0] = viol[c].x; t3[1] = viol[c].y; t3[2] = viol[c].z;
          tri.push_back(t3);
          SparseRow row = tripod_row(S, t3[0], t3[1], t3[2]);
          int i = glp_add_rows(glp, 1);
          for (size_t e = 0; e < row.size(); ++e) { ind[e + 1] = row[e].first + 1; coef[e + 1] = 2.0 * row[e].second; }
          glp_set_mat_row(glp, i, (int)row.size(), &ind[0], &coef[0]);
          glp_set_row_bnds(glp, i, GLP_UP, 0.0, 1.0);
          ++added;
        }
        if (added > 0) {
          if (verbose > 1) std::cout << "added " << added << " exactly violated tripods; resuming" << std::endl;
          continue;   // back to the floating point loop, warm started
        }
      }
      if (bc == BC_CERTIFIED) {
        LB = vb; UB = vb; have_lb = have_ub = true; Dbest = Rational(1);
        best_t = tb;
        basis_certified = true;
      } else if (!exact_done) {
        // Fallback: GLPK's exact simplex, whose reported values are then rounded below.
        glp_smcp xparm;
        glp_init_smcp(&xparm);
        xparm.msg_lev = lp_verbose ? GLP_MSG_ON : GLP_MSG_OFF;
        int xret = glp_exact(glp, &xparm);
        if (xret == 0 && glp_get_status(glp) == GLP_OPT) {
          for (int j = 0; j < S.dim; ++j) td[j] = glp_get_col_prim(glp, j + 1);
          for (size_t r = 0; r < tri.size(); ++r) duals[r] = glp_get_row_dual(glp, (int)r + 1);
        }
      }
    }
    static const i64 maxdens[4] = {1000LL, 100000LL, 10000000LL, 1000000000LL};
    // Upper bound without solving an exact LP: round GLPK's dual multipliers y to rationals and
    // check exactly that y >= 0 and sum_r y_r (2 a_r) = c.  By weak duality c.t <= sum_r y_r for
    // every phi with 2 phi(tau) <= 1 for all tripods, so (sum_r y_r)/2 bounds the answer.
    if (!basis_certified && duals.size() == tri.size()) {
      std::vector<SparseRow> drows(tri.size());
      for (size_t r = 0; r < tri.size(); ++r)
        if (duals[r] > 1e-12 || duals[r] < -1e-12) drows[r] = tripod_row(S, tri[r][0], tri[r][1], tri[r][2]);
      if (verbose > 2) {
        int nz = 0; double mn = 1e300, mx = 0;
        std::vector<double> res(S.dim, 0.0);
        for (size_t r = 0; r < tri.size(); ++r) {
          if (duals[r] < 1e-12 && duals[r] > -1e-12) continue;
          ++nz; mn = std::min(mn, std::fabs(duals[r])); mx = std::max(mx, std::fabs(duals[r]));
          for (size_t e = 0; e < drows[r].size(); ++e) res[drows[r][e].first] += duals[r] * 2 * drows[r][e].second;
        }
        double worst = 0;
        for (int j = 0; j < S.dim; ++j) worst = std::max(worst, std::fabs(res[j] - obj[j]));
        int at_bound = 0;
        for (int j = 0; j < S.dim; ++j) if (glp_get_col_stat(glp, j + 1) != GLP_BS) ++at_bound;
        std::cout << "duals: " << nz << " nonzero, |y| in [" << mn << ", " << mx << "], residual " << worst
                  << ", nonbasic columns " << at_bound << std::endl;
      }
      for (int m = 0; m < 4; ++m) {
        std::vector<Rational> lhs(S.dim, Rational(0));
        Rational ysum(0);
        bool ok = true;
        for (size_t r = 0; r < tri.size() && ok; ++r) {
          if (duals[r] < 1e-12 && duals[r] > -1e-12) continue;
          Rational y = round_rational(duals[r], maxdens[m]);
          if (y < 0) { ok = false; break; }
          if (y == 0) continue;
          ysum += y;
          for (size_t e = 0; e < drows[r].size(); ++e) lhs[drows[r][e].first] += y * (2 * drows[r][e].second);
        }
        for (int j = 0; j < S.dim && ok; ++j) if (!(lhs[j] == obj[j])) ok = false;
        if (ok) {
          Rational u = ysum / 2;
          if (!have_ub || u < UB) { UB = u; have_ub = true; }
          break;
        }
      }
    }
    // Lower bound: round the floating point optimum to rationals and compute its defect exactly.
    for (int m = 0; m < 4 && !basis_certified; ++m) {
      std::vector<Rational> tc(S.dim);
      for (int j = 0; j < S.dim; ++j) tc[j] = round_rational(td[j], maxdens[m]);
      Rational r, D;
      if (exact_ratio(S, obj, tc, r, D, NULL) && (!have_lb || r > LB)) { LB = r; Dbest = D; have_lb = true; best_t = tc; }
      if (have_lb && have_ub && LB == UB) break;
    }
    bool dual_certified = have_lb && have_ub && LB == UB;
    if (verbose > 1 && !basis_certified) {
      std::cout << "dual certificate: " << (have_ub ? "valid" : "not found");
      if (have_ub) std::cout << ", upper bound " << UB;
      if (have_lb) std::cout << ", lower bound " << LB;
      std::cout << ", " << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
    }
    // The rows with nonzero dual multipliers at the floating point optimum certify it, so the
    // relaxation made of them alone (at most dim rows) has the same optimum.  Start the exact
    // LP with those; if the duals are unavailable, use the tight rows.
    std::vector<std::vector<int> > act;
    bool have_duals = (duals.size() == tri.size());
    for (size_t r = 0; r < tri.size(); ++r) {
      if (have_duals) {
        if (duals[r] > 1e-9 || duals[r] < -1e-9) act.push_back(tri[r]);
      } else {
        SparseRow row = tripod_row(S, tri[r][0], tri[r][1], tri[r][2]);
        if (row_value(row, td) > 1 - 1e-6) act.push_back(tri[r]);
      }
    }
    if (verbose > 1 && !dual_certified) std::cout << "exact LP starts with " << act.size() << " rows" << std::endl;
    std::set<i64> act_set;
    for (size_t r = 0; r < act.size(); ++r) act_set.insert((act[r][0] * NL + act[r][1]) * NL + act[r][2]);
    bool unbounded = false, certified = dual_certified, added_all = false;
    while (!certified) {
      std::vector<SparseRow> rows;
      for (size_t r = 0; r < act.size(); ++r) rows.push_back(tripod_row(S, act[r][0], act[r][1], act[r][2]));
      SparseLPSolveCode code = solve_restricted(S, obj, rows, M, EXLP, lp_verbose, td, tq, box_d, box_q, false);
      ++rounds;
      if (code != LP_OPTIMAL) {
        if (!added_all) {   // unbounded: fall back to every row of the floating point phase
          for (size_t r = 0; r < tri.size(); ++r) {
            i64 key = (tri[r][0] * NL + tri[r][1]) * NL + tri[r][2];
            if (!act_set.count(key)) { act_set.insert(key); act.push_back(tri[r]); }
          }
          added_all = true;
          continue;
        }
        unbounded = true;
        break;
      }
      Rational ub_lp(0);
      for (int j = 0; j < S.dim; ++j) if (obj[j]) ub_lp += tq[j] * obj[j];
      ub_lp /= 2;
      if (!have_ub || ub_lp < UB) { UB = ub_lp; have_ub = true; }
      std::vector<Cut> cuts;
      Rational r, D;
      if (exact_ratio(S, obj, tq, r, D, &cuts) && (!have_lb || r > LB)) {
        LB = r; Dbest = D; have_lb = true; best_t = tq;
      }
      if (verbose > 1) {
        std::cout << "exact round: " << act.size() << " tripods, upper bound " << UB;
        if (have_lb) std::cout << ", lower bound " << LB;
        std::cout << ", " << (double)(clock() - t0) / CLOCKS_PER_SEC << " s" << std::endl;
      }
      if (have_lb && LB == UB) { certified = true; break; }
      if (cuts.empty()) break;   // cannot happen: a feasible EXLP vertex has ratio >= UB
      int added = 0;
      for (size_t c = 0; c < cuts.size() && added < K; ++c) {
        i64 key = (cuts[c].x * NL + cuts[c].y) * NL + cuts[c].z;
        if (act_set.count(key)) continue;
        act_set.insert(key);
        std::vector<int> t3(3); t3[0] = cuts[c].x; t3[1] = cuts[c].y; t3[2] = cuts[c].z;
        act.push_back(t3);
        ++added;
      }
      if (added == 0) break;
    }
    if (unbounded) {
      M *= 100;
      if (verbose > 1) std::cout << "exact LP unbounded; enlarging the box to " << M << "\n";
      if (M > 100000000) { std::cout << "Box keeps growing; giving up\n"; return 1; }
      for (int j = 0; j < S.dim; ++j) glp_set_col_bnds(glp, j + 1, GLP_DB, -(double)M, (double)M);
      continue;
    }
    double secs = (double)(clock() - t0) / CLOCKS_PER_SEC;
    if (!certified) {
      std::cout << "Could not certify: " << LB << " <= sup_{Q_" << ell << "} phi(C)/2D(phi) <= " << UB << "\n";
      return 1;
    }
    if (verbose == 0) std::cout << UB.get_d() << "\n";   // quiet output: the value alone, as in -train
    if (verbose > 0) {
      std::cout << "sup_{Q_" << ell << "} phi(C)/2D(phi) = " << UB << " = " << UB.get_d() << "\n";
      if (verbose > 1)
        std::cout << "(certified exactly: an exact phi attains it, and " << (basis_certified ? "the exact duals of the final basis" : dual_certified ? "an exact dual certificate" : "an exact relaxation") << " bound it; "
                  << act.size() << " tripods, " << rounds << " LP solves, " << secs << " s)\n";
    }
    if (verbose > 2) {
      std::cout << "extremal phi = sum t_w (C^w - C^{w^-1}), normalized to defect 1:\n";
      for (int j = 0; j < S.dim; ++j) {
        if (best_t[j] == 0) continue;
        int r = S.col_rep[j];
        for (size_t wi = 0; wi < S.words.size(); ++wi) {
          if (S.rep[wi] == r && S.sgn[wi] == 1) {
            std::string w;
            for (size_t q = 0; q < S.words[wi].size(); ++q) {
              int l = S.words[wi][q];
              w += (l < k ? (char)('a' + l) : (char)('A' + l - k));
            }
            std::cout << "  " << best_t[j] / Dbest << " " << w << "\n";
            break;
          }
        }
      }
    }
    break;
  }
  glp_delete_prob(glp);
  return 0;
}

}  // namespace TRIPOD
