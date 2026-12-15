#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <unordered_map>

using namespace Rcpp;

// Bilinear interpolation from a regular grid to points.
// [[Rcpp::export]]
NumericVector interp_grid_pts_cpp(const NumericMatrix& field,
                                  const NumericVector& x,
                                  const NumericVector& y,
                                  const NumericVector& xr,
                                  const NumericVector& yr) {
  const int ng = field.nrow();
  const int n = x.size();
  NumericVector out(n);
  const double xmin = xr[0], xmax = xr[1];
  const double ymin = yr[0], ymax = yr[1];
  const double xscale = (ng - 1.0) / (xmax - xmin);
  const double yscale = (ng - 1.0) / (ymax - ymin);
  for (int p = 0; p < n; ++p) {
    double u = (x[p] - xmin) * xscale + 1.0;
    double v = (y[p] - ymin) * yscale + 1.0;
    if (u < 1.0) u = 1.0;
    if (u > ng - 1e-9) u = ng - 1e-9;
    if (v < 1.0) v = 1.0;
    if (v > ng - 1e-9) v = ng - 1e-9;
    const int i0 = static_cast<int>(std::floor(u));
    const int j0 = static_cast<int>(std::floor(v));
    const double du = u - i0;
    const double dv = v - j0;
    const double f00 = field(i0 - 1, j0 - 1);
    const double f10 = field(i0, j0 - 1);
    const double f01 = field(i0 - 1, j0);
    const double f11 = field(i0, j0);
    out[p] = (1.0 - du) * (1.0 - dv) * f00 +
             du * (1.0 - dv) * f10 +
             (1.0 - du) * dv * f01 +
             du * dv * f11;
  }
  return out;
}

// Marginal abundance calibration for mutually exclusive labels.
// [[Rcpp::export]]
List calibrate_probs_cpp(const NumericMatrix& m_pts,
                         const NumericVector& abundances,
                         int max_iter = 120,
                         double tol = 1e-7) {
  const int n = m_pts.nrow();
  const int K = m_pts.ncol();
  NumericVector c_scale(K);
  for (int k = 0; k < K; ++k) {
    double mean_m = 0.0;
    for (int i = 0; i < n; ++i) mean_m += m_pts(i, k);
    mean_m /= n;
    c_scale[k] = abundances[k] / mean_m;
  }
  NumericMatrix probs(n, K);
  bool converged = false;
  int iter = 0;
  for (iter = 0; iter < max_iter; ++iter) {
    for (int i = 0; i < n; ++i) {
      double tot = 0.0;
      for (int k = 0; k < K; ++k) {
        probs(i, k) = m_pts(i, k) * c_scale[k];
        tot += probs(i, k);
      }
      if (tot > 1.0) {
        const double cap = 1.0 / tot;
        for (int k = 0; k < K; ++k) probs(i, k) *= cap;
      }
    }
    NumericVector mean_p(K);
    for (int k = 0; k < K; ++k) {
      double s = 0.0;
      for (int i = 0; i < n; ++i) s += probs(i, k);
      mean_p[k] = s / n;
    }
    double maxdiff = 0.0;
    for (int k = 0; k < K; ++k) {
      const double d = std::abs(mean_p[k] - abundances[k]);
      if (d > maxdiff) maxdiff = d;
    }
    if (maxdiff < tol) {
      converged = true;
      break;
    }
    for (int k = 0; k < K; ++k) {
      c_scale[k] *= abundances[k] / std::max(mean_p[k], 1e-12);
    }
    if ((iter + 1) % 10 == 0) Rcpp::checkUserInterrupt();
  }
  double cap_count = 0.0;
  for (int i = 0; i < n; ++i) {
    double tot = 0.0;
    for (int k = 0; k < K; ++k) tot += m_pts(i, k) * c_scale[k];
    if (tot > 1.0) cap_count += 1.0;
  }
  return List::create(_["probs"] = probs,
                      _["c_scale"] = c_scale,
                      _["cap_fraction"] = cap_count / n,
                      _["converged"] = converged,
                      _["iterations"] = iter + 1);
}

// Sample mutually exclusive labels (1 = Background, 2..K+1 = types).
// [[Rcpp::export]]
IntegerVector sample_labels_cpp(const NumericMatrix& full_probs) {
  const int n = full_probs.nrow();
  const int L = full_probs.ncol();
  IntegerVector out(n);
  for (int i = 0; i < n; ++i) {
    const double u = R::runif(0.0, 1.0);
    double cum = 0.0;
    int lab = L;
    for (int j = 0; j < L; ++j) {
      cum += full_probs(i, j);
      if (u < cum) {
        lab = j + 1;
        break;
      }
    }
    out[i] = lab;
  }
  return out;
}

// Analytical M-LGCP L(r) - r curve.
// [[Rcpp::export]]
NumericVector theoretical_L_minus_r_cpp(const NumericVector& r_vals,
                                        double sigma_i, double sigma_j,
                                        double phi_i, double phi_j,
                                        double rho_ij) {
  const int n = r_vals.size();
  NumericVector out(n, 0.0);
  double r_max = 0.0;
  for (int i = 0; i < n; ++i) if (r_vals[i] > r_max) r_max = r_vals[i];
  if (r_max <= 0.0 || sigma_i == 0.0 || sigma_j == 0.0 || std::abs(rho_ij) < 1e-10) return out;
  const int m = 300;
  const double du = r_max / (m - 1);
  const double phi2_sum = phi_i * phi_i + phi_j * phi_j;
  const double amp = (2.0 * phi_i * phi_j) / phi2_sum;
  std::vector<double> u(m), K_u(m), L_u(m);
  for (int i = 0; i < m; ++i) u[i] = i * du;
  K_u[0] = 0.0;
  L_u[0] = 0.0;
  double K = 0.0;
  for (int i = 1; i < m; ++i) {
    const double c0 = amp * std::exp(-(u[i - 1] * u[i - 1]) / phi2_sum);
    const double c1 = amp * std::exp(-(u[i] * u[i]) / phi2_sum);
    const double g0 = std::exp(sigma_i * sigma_j * rho_ij * c0);
    const double g1 = std::exp(sigma_i * sigma_j * rho_ij * c1);
    const double integrand0 = 2.0 * M_PI * u[i - 1] * g0;
    const double integrand1 = 2.0 * M_PI * u[i] * g1;
    K += 0.5 * (integrand0 + integrand1) * du;
    K_u[i] = K;
    L_u[i] = std::sqrt(K_u[i] / M_PI) - u[i];
  }
  for (int i = 0; i < n; ++i) {
    const double r = r_vals[i];
    const double pos = r / du;
    int idx = static_cast<int>(std::floor(pos));
    if (idx < 0) idx = 0;
    if (idx >= m - 1) idx = m - 2;
    const double frac = pos - idx;
    out[i] = L_u[idx] * (1.0 - frac) + L_u[idx + 1] * frac;
  }
  return out;
}

struct PairHash {
  std::size_t operator()(const std::pair<int, int>& p) const noexcept {
    return (static_cast<std::size_t>(static_cast<unsigned int>(p.first)) << 32) ^
           static_cast<unsigned int>(p.second);
  }
};

// Sequential hard-core thinning. Points are checked in the supplied order;
// the caller should randomize the order for an order-unbiased hard-core
// process. Returns a logical vector indicating accepted points.
// [[Rcpp::export]]
LogicalVector thin_hardcore_cpp(const NumericVector& x,
                                const NumericVector& y,
                                double min_dist) {
  const int n = x.size();
  LogicalVector keep(n, false);
  if (min_dist <= 0.0) {
    std::fill(keep.begin(), keep.end(), true);
    return keep;
  }
  std::unordered_map<std::pair<int, int>, std::vector<int>, PairHash> grid;
  const double d2 = min_dist * min_dist;
  for (int i = 0; i < n; ++i) {
    const int cx = static_cast<int>(std::floor(x[i] / min_dist));
    const int cy = static_cast<int>(std::floor(y[i] / min_dist));
    bool ok = true;
    for (int dx = -1; dx <= 1 && ok; ++dx) {
      for (int dy = -1; dy <= 1 && ok; ++dy) {
        auto it = grid.find(std::make_pair(cx + dx, cy + dy));
        if (it == grid.end()) continue;
        for (int j : it->second) {
          const double ddx = x[i] - x[j];
          const double ddy = y[i] - y[j];
          if (ddx * ddx + ddy * ddy < d2) {
            ok = false;
            break;
          }
        }
      }
    }
    if (ok) {
      keep[i] = true;
      grid[std::make_pair(cx, cy)].push_back(i);
    }
  }
  return keep;
}

// Count, for every point and every radius, how many other points lie within
// that radius. Used for the closed-form permutation-null expectation of the
// nearest-neighbour G function. Pair contributions are accumulated as a
// difference over radii and then cumulatively summed.
// [[Rcpp::export]]
IntegerMatrix g_neighbor_counts_cpp(const NumericVector& x,
                                    const NumericVector& y,
                                    const NumericVector& r_vals) {
  const int n = x.size();
  const int nr = r_vals.size();
  IntegerMatrix diff(n, nr);
  if (n < 2 || nr == 0) return diff;
  const double rmax = r_vals[nr - 1];
  const double rmax2 = rmax * rmax;
  for (int i = 0; i < n - 1; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const double dx = x[i] - x[j];
      const double dy = y[i] - y[j];
      const double d2 = dx * dx + dy * dy;
      if (d2 > rmax2) continue;
      const double d = std::sqrt(d2);
      // First radius >= d; all later radii include this pair.
      const int k = static_cast<int>(
          std::lower_bound(r_vals.begin(), r_vals.end(), d) - r_vals.begin());
      if (k < nr) {
        ++diff(i, k);
        ++diff(j, k);
      }
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int j = 1; j < nr; ++j) {
      diff(i, j) += diff(i, j - 1);
    }
  }
  return diff;
}
