// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
//
// Logistic pliable lasso (PL) and logistic group pliable lasso (GPL / svReg).
//
// Both methods minimise
//     (1/n) sum_i [ log{1 + exp(eta_i)} - y_i eta_i ]  +  penalty(beta, Theta),
//     eta = beta0 + Z theta0 + X beta + sum_j (x_j * Z) theta_j,
// where (beta0, theta0) are unpenalized. The loss is Equation (9) of the SGPL
// paper. The penalties are unchanged from the Gaussian models:
//
//   PL  (Tibshirani and Friedman 2020, Eq. 4; SGPL paper Eq. 2)
//     (1-a) lam sum_j { ||(beta_j, theta_j)||_2 + ||theta_j||_2 }
//       + a lam sum_j ||theta_j||_1
//
//   GPL (Kim, Mueller and Garcia 2021, Eq. 3; SGPL paper Eq. 3)
//     (1-a) lam sum_l sqrt(p_l) { ||(beta_l, theta_l.)||_2
//                      + sum_g sqrt(p_g)/sqrt(1+K) ||theta_lg||_2 }
//       + a lam sum_j ||theta_j||_1
//
// In both penalties the groups are nested (single theta entries, then modifier
// groups, then the whole X group), so the proximal operator is an exact
// leaf-to-root composition of shrinkage steps (Jenatton et al. 2011).
//
// Algorithm: accelerated proximal gradient (FISTA) with adaptive restart, as in
// the Gaussian solver svreg_fast.cpp, with three changes:
//   * squared-error loss replaced by the logistic loss;
//   * (beta0, theta0) cannot be projected out, so they are updated jointly with
//     the penalized coefficients, on an orthonormal basis of span(1, Z);
//   * the stopping rule is the size of the proximal-gradient residual, which is
//     zero if and only if the point is a global minimiser.

#include <RcppArmadillo.h>
#include <vector>
#include <cmath>
using namespace Rcpp;
using arma::vec; using arma::mat; using arma::uvec; using arma::uword; using arma::cube;

struct Pen {
  uword p, K;
  std::vector<uvec> gx;               // predictors in each X group
  std::vector<uvec> all;              // coordinates of (beta_l, theta_l.)
  std::vector<std::vector<uvec>> sub; // coordinates of theta_lg
  std::vector<double> wx;             // weight of ||(beta_l, theta_l.)||
  std::vector<std::vector<double>> wsub; // weight of ||theta_lg||
};

// Coefficient layout: beta (p), then theta_1 (K), ..., theta_p (K).
static Pen make_pen(uword p, uword K, const arma::ivec& groups_x,
                    const arma::ivec& groups_z, bool gpl) {
  Pen P; P.p = p; P.K = K;
  std::vector<uvec> gz;
  if (gpl) {
    arma::ivec ux = arma::unique(groups_x), uz = arma::unique(groups_z);
    for (int a : ux) P.gx.push_back(arma::find(groups_x == a));
    for (int a : uz) gz.push_back(arma::find(groups_z == a));
  } else {                            // PL: singleton X groups, one Z group
    for (uword j = 0; j < p; ++j) P.gx.push_back(uvec{j});
    gz.push_back(arma::regspace<uvec>(0, K - 1));
  }
  for (const uvec& J : P.gx) {
    const double pl = J.n_elem;
    uvec all(J.n_elem * (K + 1)); uword c = 0;
    for (uword j : J) all(c++) = j;
    for (uword j : J) for (uword k = 0; k < K; ++k) all(c++) = p + j * K + k;
    std::vector<uvec> sub; std::vector<double> ws;
    for (const uvec& G : gz) {
      uvec id(J.n_elem * G.n_elem); uword d = 0;
      for (uword j : J) for (uword k : G) id(d++) = p + j * K + k;
      sub.push_back(id);
      ws.push_back(gpl ? std::sqrt(pl * G.n_elem / (1.0 + K)) : 1.0);
    }
    P.all.push_back(all); P.sub.push_back(sub);
    P.wx.push_back(gpl ? std::sqrt(pl) : 1.0); P.wsub.push_back(ws);
  }
  return P;
}

static inline double norm_at(const vec& v, const uvec& id) {
  double s = 0; for (uword i : id) s += v(i) * v(i); return std::sqrt(s);
}
static inline void shrink_at(vec& v, const uvec& id, double t) {
  const double nv = norm_at(v, id);
  const double f = (nv <= t) ? 0.0 : 1.0 - t / nv;
  for (uword i : id) v(i) *= f;
}

// Exact proximal operator of t * penalty (in place)
static void prox(vec& v, const Pen& P, double t, double lam, double alpha) {
  const double t1 = t * lam * (1.0 - alpha), t2 = t * lam * alpha;
  for (uword q = P.p; q < v.n_elem; ++q) {        // element-wise, theta only
    const double a = std::abs(v(q)) - t2;
    v(q) = a > 0 ? std::copysign(a, v(q)) : 0.0;
  }
  for (std::size_t l = 0; l < P.gx.size(); ++l) {
    for (std::size_t g = 0; g < P.sub[l].size(); ++g)
      shrink_at(v, P.sub[l][g], t1 * P.wsub[l][g]);
    shrink_at(v, P.all[l], t1 * P.wx[l]);
  }
}

static double penalty(const vec& v, const Pen& P, double lam, double alpha) {
  double s = 0;
  for (std::size_t l = 0; l < P.gx.size(); ++l) {
    s += P.wx[l] * norm_at(v, P.all[l]);
    for (std::size_t g = 0; g < P.sub[l].size(); ++g)
      s += P.wsub[l][g] * norm_at(v, P.sub[l][g]);
  }
  double l1 = 0; for (uword q = P.p; q < v.n_elem; ++q) l1 += std::abs(v(q));
  return lam * ((1.0 - alpha) * s + alpha * l1);
}

static vec pen_fit(const mat& X, const mat& Z, const vec& v) {       // H v
  const uword p = X.n_cols, K = Z.n_cols;
  const mat Th(const_cast<double*>(v.memptr()) + p, K, p, false, true);
  mat M = Z * Th; M.each_row() += v.head(p).t();
  return arma::sum(X % M, 1);
}
static vec pen_cross(const mat& X, const mat& Z, const vec& w) {     // H' w
  const mat Xw = X.each_col() % w;
  return arma::join_cols(arma::sum(Xw, 0).t(), arma::vectorise(Z.t() * Xw));
}
static double log_loss(const vec& y, const vec& eta) {
  double s = 0;
  for (uword i = 0; i < y.n_elem; ++i) {
    const double e = eta(i);
    s += e > 0 ? (1.0 - y(i)) * e + std::log1p(std::exp(-e))
               : -y(i) * e + std::log1p(std::exp(e));
  }
  return s / y.n_elem;
}
static vec resid(const vec& y, const vec& eta) {                     // mu - y
  return 1.0 / (1.0 + arma::exp(-eta)) - y;
}

// Fits the whole (decreasing) lambda path with warm starts.
// [[Rcpp::export]]
List pl_gpl_logit_path_cpp(const arma::mat& X, const arma::mat& Z, const arma::vec& y,
                           const arma::vec& lambda_seq, double alpha, bool gpl,
                           const arma::ivec& groups_x, const arma::ivec& groups_z,
                           double tol, int max_iter, bool zlinear = true) {
  const uword n = X.n_rows, p = X.n_cols, K = Z.n_cols, L = lambda_seq.n_elem;
  const Pen P = make_pen(p, K, groups_x, groups_z, gpl);

  // Orthonormal basis of span(1, Z), scaled so that columns have mean square 1
  // (span(1) only when zlinear = false, i.e. theta0 is fixed at zero)
  const mat W = zlinear ? mat(arma::join_rows(arma::ones<vec>(n), Z)) : mat(n, 1, arma::fill::ones);
  const mat Q = arma::orth(W) * std::sqrt((double)n);
  const mat back = arma::pinv(W) * Q;             // basis coefs -> (beta0, theta0)

  // Global Lipschitz constant of the logistic gradient, 1/(4n) * lmax(A A'),
  // from the n x n Gram matrix A A' = Q Q' + (X X') o (1 + Z Z').
  const mat Gram = Q * Q.t() + (X * X.t()) % (1.0 + Z * Z.t());
  const vec ev = arma::eig_sym(arma::symmatu(Gram));
  const double t_safe = 4.0 * n / (ev.max() * (1.0 + 1e-10));

  mat beta(p, L), theta0(K, L); cube Theta(K, p, L);
  vec beta0(L), obj(L), loss(L), kkt(L); arma::ivec niter(L); LogicalVector conv(L);

  vec c(Q.n_cols, arma::fill::zeros), b(p + p * K, arma::fill::zeros);
  vec eta(n, arma::fill::zeros);

  for (uword li = 0; li < L; ++li) {
    const double lam = lambda_seq(li);
    double t = t_safe, tk = 1.0, crit = arma::datum::inf; int it = 0;
    vec zc = c, zb = b, zeta = eta;               // extrapolated point
    for (it = 1; it <= max_iter; ++it) {
      if (it % 50 == 0) Rcpp::checkUserInterrupt();
      const vec r = resid(y, zeta) / (double)n;
      const vec gc = Q.t() * r, gb = pen_cross(X, Z, r);
      const double fz = log_loss(y, zeta);
      vec cn, bn, etan;
      t *= 1.1;                                   // try a slightly longer step
      while (true) {
        cn = zc - t * gc; bn = zb - t * gb; prox(bn, P, t, lam, alpha);
        etan = Q * cn + pen_fit(X, Z, bn);
        if (t <= t_safe) break;                   // majorisation is guaranteed
        const vec dc = cn - zc, db = bn - zb;
        const double q = fz + arma::dot(gc, dc) + arma::dot(gb, db) +
          0.5 * (arma::dot(dc, dc) + arma::dot(db, db)) / t;
        if (log_loss(y, etan) <= q) break;
        t = std::max(0.7 * t, t_safe);
      }
      // proximal-gradient residual at the extrapolated point
      const vec rc = (zc - cn) / t, rb = (zb - bn) / t;
      crit = std::max(arma::abs(rc).max(), arma::abs(rb).max());
      // gradient-based adaptive restart (O'Donoghue and Candes 2015)
      const double s = arma::dot(rc, cn - c) + arma::dot(rb, bn - b);
      if (s > 0) tk = 1.0;
      const double tn = 0.5 * (1.0 + std::sqrt(1.0 + 4.0 * tk * tk));
      const double m = (tk - 1.0) / tn;
      zc = cn + m * (cn - c); zb = bn + m * (bn - b); zeta = etan + m * (etan - eta);
      c = cn; b = bn; eta = etan; tk = tn;
      if (crit <= tol) break;
    }
    const vec full = back * c;
    beta0(li) = full(0);
    if (zlinear) theta0.col(li) = full.tail(K); else theta0.col(li).zeros();
    beta.col(li) = b.head(p); Theta.slice(li) = arma::reshape(b.tail(p * K), K, p);
    loss(li) = log_loss(y, eta); obj(li) = loss(li) + penalty(b, P, lam, alpha);
    kkt(li) = crit; conv[li] = crit <= tol; niter(li) = std::min(it, max_iter);
  }
  return List::create(_["lambda_seq"] = lambda_seq, _["beta0"] = beta0,
                      _["theta0"] = theta0, _["beta"] = beta, _["Theta"] = Theta,
                      _["objective"] = obj, _["loss"] = loss, _["pg_residual"] = kkt,
                      _["converged"] = conv, _["n_iter"] = niter);
}

// Smallest lambda at which (beta, Theta) = 0 is optimal. r0 = y - mu0 is the
// null residual. Zero is optimal iff the prox of the null score is zero.
// [[Rcpp::export]]
double pl_gpl_lambda_max_cpp(const arma::mat& X, const arma::mat& Z, const arma::vec& r0,
                             double alpha, bool gpl, const arma::ivec& groups_x,
                             const arma::ivec& groups_z) {
  const Pen P = make_pen(X.n_cols, Z.n_cols, groups_x, groups_z, gpl);
  const vec s = pen_cross(X, Z, r0) / (double)X.n_rows;
  double hi = 0;
  for (std::size_t l = 0; l < P.gx.size(); ++l)
    hi = std::max(hi, norm_at(s, P.all[l]) / (P.wx[l] * (1.0 - alpha)));
  double lo = 0;
  for (int it = 0; it < 200 && hi - lo > 1e-12 * hi; ++it) {
    const double mid = 0.5 * (lo + hi); vec v = s; prox(v, P, 1.0, mid, alpha);
    if (arma::abs(v).max() == 0.0) hi = mid; else lo = mid;
  }
  return hi;
}
