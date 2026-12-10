// R5 pre-committed gates (DESIGN.md section 9): a 12 by 12 open chiral
// p-wave island, t = 1, delta = 0.45, topological mu = 2 and trivial mu = 6.
// The observable is integrated in-gap edge LDOS, not a zero-mode peak.
// The independent oracle is a dense complex Eigen solve assembled directly
// from the real-space model. All ED+kernel pins precede the n_cheb = 2048
// recurrence. No numerical result is assumed by this source.
//
// Run record (2026-12-09): every physics and KPM/oracle gate passed, but the
// topological quadrature gate failed at 9.536e-4 against 1e-8. Repeating the
// reconstruction from ED-derived moments reproduced that error exactly;
// analytic ED-moment weights matched the oracle to 2.776e-17 and KPM/ED LDOS
// values agreed to 1.403e-11. A temporary exact-cell-overlap midpoint
// diagnostic still failed at 2.527e-5 and was reverted. No parameter, bound,
// window, grid, or production source changed before the follow-up contract.
// Full CTest at this stage: 5/6, with R1-R4 green.
//
// Follow-up (DESIGN.md section 9.7), fixed before evaluation: analytic
// integration of the cosine polynomial recovered solely from the LDOS grid,
// with M = 8,17 exactness pins followed by fresh island grids 4097 and 6144.
// Every Nambu row and site keeps the 1e-8 bound; grid agreement is pinned at
// 1e-10. A primary-grid failure skips confirmation, and no third grid exists.
// Measured: both analytic pins print 0 error; every fresh-grid row and site
// passes 1e-8. Worst row/site errors are 4.302e-16 and 8.327e-16, and worst
// 4097-versus-6144 row difference is 4.580e-16. Focused R5 and full CTest
// pass; R5 is green without moving the original bound.

#include "majorana/island.hpp"

#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool ok, const std::string& name, const std::string& detail) {
  std::printf("[%s] %s: %s\n", ok ? "pass" : "FAIL", name.c_str(),
              detail.c_str());
  if (!ok)
    ++failures;
}

template <typename F>
bool throws_invalid_argument(F&& f) {
  try {
    f();
  } catch (const std::invalid_argument&) {
    return true;
  }
  return false;
}

struct ComplexED {
  std::vector<double> values;
  Eigen::MatrixXcd vectors;
};

Eigen::MatrixXcd independent_complex_island(const majorana::IslandParams& p) {
  const int ns = p.Lx * p.Ly;
  const int n = 2 * ns;
  Eigen::MatrixXcd H = Eigen::MatrixXcd::Zero(n, n);
  for (int s = 0; s < ns; ++s) {
    H(s, s) = -p.mu;
    H(ns + s, ns + s) = p.mu;
  }
  for (int y = 0; y < p.Ly; ++y) {
    for (int x = 0; x < p.Lx; ++x) {
      const int s = x + p.Lx * y;
      for (int direction = 0; direction < 2; ++direction) {
        if ((direction == 0 && x + 1 >= p.Lx) ||
            (direction == 1 && y + 1 >= p.Ly))
          continue;
        const int u = direction == 0 ? s + 1 : s + p.Lx;
        H(s, u) = -p.t;
        H(u, s) = -p.t;
        H(ns + s, ns + u) = p.t;
        H(ns + u, ns + s) = p.t;
        const std::complex<double> d =
            direction == 0 ? std::complex<double>{0.0, -p.delta}
                           : std::complex<double>{-p.delta, 0.0};
        H(s, ns + u) = d;
        H(u, ns + s) = -d;
        H(ns + s, u) = -std::conj(d);
        H(ns + u, s) = std::conj(d);
      }
    }
  }
  return H;
}

Eigen::MatrixXd realify(const Eigen::MatrixXcd& H) {
  const int n = static_cast<int>(H.rows());
  Eigen::MatrixXd R = Eigen::MatrixXd::Zero(2 * n, 2 * n);
  for (int row = 0; row < n; ++row) {
    for (int col = 0; col < n; ++col) {
      const std::complex<double> z = H(row, col);
      R(row, col) = z.real();
      R(row, col + n) = -z.imag();
      R(row + n, col) = z.imag();
      R(row + n, col + n) = z.real();
    }
  }
  return R;
}

Eigen::MatrixXd densify(const majorana::CsrMatrix& A) {
  Eigen::MatrixXd D = Eigen::MatrixXd::Zero(A.n, A.n);
  for (int row = 0; row < A.n; ++row)
    for (int p = A.row_ptr[row]; p < A.row_ptr[row + 1]; ++p)
      D(row, A.col_idx[p]) = A.values[p];
  return D;
}

ComplexED complex_ed(const Eigen::MatrixXcd& H) {
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(H);
  if (solver.info() != Eigen::Success)
    throw std::runtime_error("R5 complex ED: eigensolve failed");
  ComplexED out;
  const auto& values = solver.eigenvalues();
  out.values.assign(values.data(), values.data() + values.size());
  out.vectors = solver.eigenvectors();
  return out;
}

double phs_max(const std::vector<double>& values) {
  const int n = static_cast<int>(values.size());
  double out = 0.0;
  for (int k = 0; k < n; ++k)
    out = std::max(out, std::fabs(values[k] + values[n - 1 - k]));
  return out;
}

std::vector<double> ed_local_moments(const ComplexED& ed, int row, double a,
                                     int n_cheb) {
  std::vector<double> mu(n_cheb + 1, 0.0);
  const int n = static_cast<int>(ed.values.size());
  for (int k = 0; k < n; ++k) {
    const double weight = std::norm(ed.vectors(row, k));
    const double eps = ed.values[k] / a;
    double t_prev = 1.0;
    double t_cur = eps;
    mu[0] += weight;
    mu[1] += weight * t_cur;
    for (int m = 1; m < n_cheb; ++m) {
      const double t_next = 2.0 * eps * t_cur - t_prev;
      mu[m + 1] += weight * t_next;
      t_prev = t_cur;
      t_cur = t_next;
    }
  }
  return mu;
}

double window_weight(double eps, double th0, const std::vector<double>& g) {
  const int n_cheb = static_cast<int>(g.size()) - 1;
  double out = (std::numbers::pi - 2.0 * th0) / std::numbers::pi;
  double t_nm2 = 1.0;
  double t_nm1 = eps;
  for (int n = 2; n <= n_cheb - 1; n += 2) {
    const double t_n = 2.0 * eps * t_nm1 - t_nm2;
    const double t_np1 = 2.0 * eps * t_n - t_nm1;
    out -= (4.0 / std::numbers::pi) * g[n] * t_n * std::sin(n * th0) / n;
    t_nm2 = t_n;
    t_nm1 = t_np1;
  }
  return out;
}

double kpm_window_weight(const std::vector<double>& mu, double th0,
                         const std::vector<double>& g) {
  const int n_cheb = static_cast<int>(mu.size()) - 1;
  double out = mu[0] * (std::numbers::pi - 2.0 * th0) / std::numbers::pi;
  for (int n = 2; n <= n_cheb - 1; n += 2)
    out -= (4.0 / std::numbers::pi) * g[n] * mu[n] * std::sin(n * th0) / n;
  return out;
}

// Exact quadrature of a sampled cosine polynomial of degree n_cheb-1.
// samples[j] = f((j+1/2)*pi/M), M >= n_cheb. Only the grid values enter the
// transform; the analytic moment/ED window path is independent of this one.
long double cosine_polynomial_window(const std::vector<long double>& samples,
                                     int n_cheb, long double alpha,
                                     long double beta) {
  const int n_grid = static_cast<int>(samples.size());
  if (n_grid < 1 || n_cheb < 1 || n_cheb > n_grid)
    throw std::invalid_argument("cosine window: require 1 <= n_cheb <= n_grid");
  if (!(alpha >= 0.0L && alpha < beta && beta <= std::numbers::pi_v<long double>))
    throw std::invalid_argument("cosine window: invalid theta interval");

  const long double pi = std::numbers::pi_v<long double>;
  std::vector<long double> coefficients(n_cheb, 0.0L);
  for (int j = 0; j < n_grid; ++j) {
    const long double f = samples[j];
    coefficients[0] += f;
    if (n_cheb == 1)
      continue;
    const long double theta = pi * (j + 0.5L) / n_grid;
    const long double c = std::cos(theta);
    long double t_prev = 1.0L;
    long double t_cur = c;
    for (int n = 1; n < n_cheb; ++n) {
      coefficients[n] += f * t_cur;
      const long double t_next = 2.0L * c * t_cur - t_prev;
      t_prev = t_cur;
      t_cur = t_next;
    }
  }
  coefficients[0] /= n_grid;
  for (int n = 1; n < n_cheb; ++n)
    coefficients[n] *= 2.0L / n_grid;

  long double out = coefficients[0] * (beta - alpha);
  for (int n = 1; n < n_cheb; ++n)
    out += coefficients[n] *
           (std::sin(n * beta) - std::sin(n * alpha)) / n;
  return out;
}

double ldos_spectral_window(const std::vector<std::pair<double, double>>& dos,
                            double a, double e_win, int n_grid, int n_cheb) {
  if (n_grid < 2 || n_cheb < 1 || n_grid < n_cheb ||
      dos.size() != static_cast<std::size_t>(n_grid))
    throw std::invalid_argument("ldos spectral window: grid/degree mismatch");
  if (!(a > 0.0) || !(e_win > 0.0) || !(e_win < a))
    throw std::invalid_argument("ldos spectral window: invalid energy window");

  const long double pi = std::numbers::pi_v<long double>;
  std::vector<long double> samples(n_grid);
  for (int j = 0; j < n_grid; ++j) {
    const long double theta = pi * (j + 0.5L) / n_grid;
    const auto& point = dos[n_grid - 1 - j];
    const double expected_e = static_cast<double>(a * std::cos(theta));
    if (!(std::fabs(point.first - expected_e) <= 1e-10 * a))
      throw std::invalid_argument("ldos spectral window: energy grid mismatch");
    samples[j] = point.second * a * std::sin(theta);
  }
  const long double alpha = std::acos(static_cast<long double>(e_win) / a);
  const long double beta = pi - alpha;
  return static_cast<double>(
      cosine_polynomial_window(samples, n_cheb, alpha, beta));
}

long double known_cosine_value(const std::vector<long double>& coefficients,
                               long double theta) {
  long double out = coefficients[0];
  for (std::size_t n = 1; n < coefficients.size(); ++n)
    out += coefficients[n] * std::cos(n * theta);
  return out;
}

long double known_cosine_integral(const std::vector<long double>& coefficients,
                                  long double alpha, long double beta) {
  long double out = coefficients[0] * (beta - alpha);
  for (std::size_t n = 1; n < coefficients.size(); ++n)
    out += coefficients[n] *
           (std::sin(n * beta) - std::sin(n * alpha)) / n;
  return out;
}

void quadrature_correctness_gates() {
  char buf[256];
  const long double pi = std::numbers::pi_v<long double>;

  const std::vector<long double> coefficients = {0.4L,  0.13L, -0.07L, 0.11L,
                                                 -0.05L, 0.03L, 0.02L, -0.04L};
  std::vector<long double> samples(8);
  for (int j = 0; j < 8; ++j) {
    const long double theta = pi * (j + 0.5L) / 8;
    samples[j] = known_cosine_value(coefficients, theta);
  }
  const long double alpha = 0.37L;
  const long double beta = 2.41L;
  const long double expected = known_cosine_integral(coefficients, alpha, beta);
  const double got = static_cast<double>(
      cosine_polynomial_window(samples, 8, alpha, beta));
  const double general_error = std::fabs(got - static_cast<double>(expected));
  std::snprintf(buf, sizeof buf,
                "M = 8, degree 7, non-symmetric window: error %.3e (bound 1e-12)",
                general_error);
  check(general_error <= 1e-12,
        "independent cosine-polynomial quadrature exactness", buf);

  const int n_grid = 17;
  const double a = 2.5;
  const double e_win = 0.9;
  std::vector<long double> wrapper_coefficients(n_grid);
  wrapper_coefficients[0] = 0.8L;
  for (int n = 1; n < n_grid; ++n)
    wrapper_coefficients[n] =
        (n % 3 == 0 ? -0.04L : 0.04L) / (n * n);
  std::vector<std::pair<double, double>> dos(n_grid);
  for (int j = 0; j < n_grid; ++j) {
    const long double theta = pi * (j + 0.5L) / n_grid;
    const long double f = known_cosine_value(wrapper_coefficients, theta);
    dos[n_grid - 1 - j] = {static_cast<double>(a * std::cos(theta)),
                           static_cast<double>(f / (a * std::sin(theta)))};
  }
  const long double wrapper_alpha =
      std::acos(static_cast<long double>(e_win) / a);
  const long double wrapper_beta = pi - wrapper_alpha;
  const long double wrapper_expected = known_cosine_integral(
      wrapper_coefficients, wrapper_alpha, wrapper_beta);
  const double wrapper_got =
      ldos_spectral_window(dos, a, e_win, n_grid, n_grid);
  const double wrapper_error =
      std::fabs(wrapper_got - static_cast<double>(wrapper_expected));
  std::snprintf(buf, sizeof buf,
                "M = 17, degree 16, LDOS ordering/scaling: error %.3e (bound 1e-12)",
                wrapper_error);
  check(wrapper_error <= 1e-12,
        "independent LDOS-grid spectral-window wrapper", buf);

  check(throws_invalid_argument(
            [&] { ldos_spectral_window(dos, a, e_win, n_grid, n_grid + 1); }),
        "spectral quadrature rejects n_grid < n_cheb", "invalid_argument");
  const auto short_dos = std::vector<std::pair<double, double>>(16);
  check(throws_invalid_argument(
            [&] { ldos_spectral_window(short_dos, a, e_win, n_grid, n_grid); }),
        "spectral quadrature rejects malformed grid size", "invalid_argument");
}

void run_case(const char* name, bool topological, double mu) {
  using namespace majorana;
  char buf[768];
  constexpr int n_cheb = 2048;
  constexpr int primary_grid = 4097;
  constexpr int confirmation_grid = 6144;
  constexpr double e_win = 0.25;
  const int failures_at_entry = failures;

  const IslandParams params{12, 12, 1.0, 0.45, mu};
  const int ns = params.Lx * params.Ly;
  const int n = 2 * ns;
  const int edge = island_site(params, 0, params.Ly / 2);
  const int bulk = island_site(params, params.Lx / 2, params.Ly / 2);
  const std::array<int, 4> rows = {edge, bulk, ns + edge, ns + bulk};
  const std::array<const char*, 4> row_names = {"edge electron", "bulk electron",
                                                "edge hole", "bulk hole"};
  const CsrMatrix R = chiral_pwave_island(params);
  const Eigen::MatrixXcd H = independent_complex_island(params);
  const double a = island_spectral_bound(params);
  const double expected_a = std::sqrt(mu * mu + 8.0 * mu + 16.0 +
                                      8.0 * params.delta * params.delta);

  const int bonds = (params.Lx - 1) * params.Ly +
                    params.Lx * (params.Ly - 1);
  std::snprintf(buf, sizeof buf, "%s: n(R) = %d (expect %d), nnz = %d (expect %d)",
                name, R.n, 4 * ns, R.nnz(), 4 * ns + 16 * bonds);
  check(R.n == 4 * ns && R.nnz() == 4 * ns + 16 * bonds,
        std::string(name) + " open-island dimensions and bond count", buf);

  const Eigen::MatrixXd dense_R = densify(R);
  const double realification_error = (dense_R - realify(H)).cwiseAbs().maxCoeff();
  double symmetry_error = 0.0;
  for (int row = 0; row < R.n; ++row)
    for (int col = 0; col < R.n; ++col)
      symmetry_error = std::max(symmetry_error,
                                std::fabs(dense_R(row, col) - dense_R(col, row)));
  const double hermitian_error = (H - H.adjoint()).cwiseAbs().maxCoeff();
  std::snprintf(buf, sizeof buf,
                "%s: realification %.3e (bound 1e-14), R symmetry %.3e, "
                "H Hermiticity %.3e",
                name, realification_error, symmetry_error, hermitian_error);
  check(realification_error <= 1e-14 && symmetry_error == 0.0 &&
            hermitian_error <= 1e-14,
        std::string(name) + " independent dense construction", buf);
  std::snprintf(buf, sizeof buf, "%s: a = %.17g, formula difference %.3e", name,
                a, std::fabs(a - expected_a));
  check(std::fabs(a - expected_a) <= 1e-15,
        std::string(name) + " spectral-bound arithmetic", buf);

  const ComplexED ed = complex_ed(H);
  const double phs = phs_max(ed.values);
  const double trace = std::abs(H.trace());
  double scaled_max = 0.0;
  double min_abs_e = ed.values.empty() ? 0.0 : std::fabs(ed.values[0]);
  for (double energy : ed.values) {
    scaled_max = std::max(scaled_max, std::fabs(energy / a));
    min_abs_e = std::min(min_abs_e, std::fabs(energy));
  }
  std::snprintf(buf, sizeof buf,
                "%s: PHS %.3e and |Tr H| %.3e (bounds 1e-12), max|E/a| "
                "%.17g, min|E| %.6f",
                name, phs, trace, scaled_max, min_abs_e);
  check(phs < 1e-12 && trace < 1e-12 && scaled_max < 1.0,
        std::string(name) + " complex-ED symmetry and rescaling", buf);

  const double bulk_gap = topological ? 2.0 * params.delta : 2.0;
  const double resolution = std::numbers::pi * a / n_cheb;
  const double gap_divisor = topological ? 3.0 : 8.0;
  std::snprintf(buf, sizeof buf,
                "%s: E_win/dE_KPM = %.6f (bound >= 16), E_win/(bulk gap) = "
                "%.6f (bound <= %.6f)",
                name, e_win / resolution, e_win / bulk_gap, 1.0 / gap_divisor);
  check(e_win / resolution >= 16.0 && e_win <= bulk_gap / gap_divisor,
        std::string(name) + " pre-recurrence resolution budget", buf);

  double moment_error = 0.0;
  for (int row : rows) {
    const LdosParams lp{16, a, 0.0};
    const std::vector<double> got = island_local_moments(R, row, lp);
    const std::vector<double> ref = ed_local_moments(ed, row, a, 16);
    for (int m = 0; m <= 16; ++m)
      moment_error = std::max(moment_error, std::fabs(got[m] - ref[m]));
  }
  std::snprintf(buf, sizeof buf,
                "%s: four-row low-order moment linf %.3e (bound 1e-13)", name,
                moment_error);
  check(moment_error <= 1e-13,
        std::string(name) + " realified moments vs independent complex ED", buf);

  int n_in_window = 0;
  double min_perimeter_weight = 1.0;
  double raw_edge = 0.0;
  double raw_bulk = 0.0;
  for (int k = 0; k < n; ++k) {
    if (std::fabs(ed.values[k]) > e_win)
      continue;
    ++n_in_window;
    double perimeter = 0.0;
    for (int y = 0; y < params.Ly; ++y) {
      for (int x = 0; x < params.Lx; ++x) {
        const int s = x + params.Lx * y;
        const double weight =
            std::norm(ed.vectors(s, k)) + std::norm(ed.vectors(ns + s, k));
        if (x == 0 || x + 1 == params.Lx || y == 0 || y + 1 == params.Ly)
          perimeter += weight;
      }
    }
    min_perimeter_weight = std::min(min_perimeter_weight, perimeter);
    raw_edge += std::norm(ed.vectors(edge, k)) +
                std::norm(ed.vectors(ns + edge, k));
    raw_bulk += std::norm(ed.vectors(bulk, k)) +
                std::norm(ed.vectors(ns + bulk, k));
  }
  std::snprintf(buf, sizeof buf,
                "%s ED: %d in-window states, min perimeter weight %.6f, raw "
                "edge weight %.6e, bulk %.6e, edge/bulk ",
                name, n_in_window, min_perimeter_weight, raw_edge, raw_bulk);
  std::printf("[info] %s%.6f\n", buf, raw_edge / raw_bulk);
  if (topological) {
    check(n_in_window >= 2 && min_perimeter_weight >= 0.5,
          "topological ED: majority-perimeter in-gap modes",
          "at least two states, every perimeter weight >= 0.5");
    check(raw_edge >= 1e-4 && raw_edge >= 2.0 * raw_bulk,
          "topological ED: edge/bulk contrast",
          "edge >= 1e-4 and edge >= 2*bulk (pre-committed)");
  } else {
    std::snprintf(buf, sizeof buf, "%d states in |E| <= %.2f (required 0)",
                  n_in_window, e_win);
    check(n_in_window == 0, "trivial ED: empty in-gap window", buf);
  }

  const std::vector<double> g = jackson_kernel(n_cheb);
  const double th0 = std::acos(e_win / a);
  std::array<double, 4> predicted{};
  std::array<double, 4> leakage{};
  for (int j = 0; j < 4; ++j) {
    for (int k = 0; k < n; ++k) {
      const double weight = std::norm(ed.vectors(rows[j], k));
      const double capture = window_weight(ed.values[k] / a, th0, g);
      predicted[j] += weight * capture;
      leakage[j] += weight * std::fabs(capture);
    }
  }
  std::printf("[info] %s pins before high-order KPM: edge site %.12e, bulk "
              "site %.12e\n",
              name, predicted[0] + predicted[2], predicted[1] + predicted[3]);

  if (failures != failures_at_entry) {
    std::printf("[info] %s: high-order recurrence skipped after an oracle or "
                "budget failure\n",
                name);
    return;
  }

  std::array<std::vector<double>, 4> moments;
  std::array<double, 4> window{};
  double cross_gate = 0.0;
  for (int j = 0; j < 4; ++j) {
    const LdosParams lp{n_cheb, a, 0.0};
    moments[j] = island_local_moments(R, rows[j], lp);
    window[j] = kpm_window_weight(moments[j], th0, g);
    cross_gate = std::max(cross_gate, std::fabs(window[j] - predicted[j]));
    std::snprintf(buf, sizeof buf,
                  "%s %s: W %.12e, W_pred %.12e, |difference| %.3e", name,
                  row_names[j], window[j], predicted[j],
                  std::fabs(window[j] - predicted[j]));
    std::printf("[info] %s\n", buf);
  }
  std::snprintf(buf, sizeof buf,
                "%s: worst per-row window cross-gate %.3e (bound 1e-9)", name,
                cross_gate);
  check(cross_gate <= 1e-9, std::string(name) + " Kill 2 window cross-gate",
        buf);

  const double kpm_edge = window[0] + window[2];
  const double kpm_bulk = window[1] + window[3];
  std::snprintf(buf, sizeof buf,
                "%s KPM: edge site %.12e, bulk site %.12e, edge/bulk %.6f",
                name, kpm_edge, kpm_bulk, kpm_edge / kpm_bulk);
  std::printf("[info] %s\n", buf);
  if (topological) {
    check(kpm_edge >= 1e-4 && kpm_edge >= 2.0 * kpm_bulk,
          "topological KPM: edge/bulk contrast",
          "edge >= 1e-4 and edge >= 2*bulk (pre-committed)");
  } else {
    double worst_margin = -1e300;
    double ceiling_at_worst = 0.0;
    for (int j = 0; j < 4; ++j) {
      const double ceiling = leakage[j] + 1e-9;
      if (window[j] - ceiling > worst_margin) {
        worst_margin = window[j] - ceiling;
        ceiling_at_worst = ceiling;
      }
    }
    std::snprintf(buf, sizeof buf,
                  "worst W-ceiling %.3e (ceiling %.3e; required <= 0)",
                  worst_margin, ceiling_at_worst);
    check(worst_margin <= 0.0, "trivial KPM: exact kernel-leakage ceilings",
          buf);
  }

  if (topological) {
    const LdosParams lp{n_cheb, a, 0.0};
    const std::vector<double> repeated = island_local_moments(R, edge, lp);
    check(repeated == moments[0], "topological edge recurrence reproducibility",
          "second run bitwise-identical");
  }

  auto evaluate_grid = [&](int n_grid, std::array<double, 4>& quadrature,
                           double& site_error) {
    double row_error = 0.0;
    site_error = 0.0;
    for (int j = 0; j < 4; ++j) {
      const auto dos = ldos(moments[j], g, a, 0.0, n_grid);
      quadrature[j] =
          ldos_spectral_window(dos, a, e_win, n_grid, n_cheb);
      const double error = std::fabs(quadrature[j] - window[j]);
      row_error = std::max(row_error, error);
      std::printf("[info] %s n_grid = %d %s: Q %.12e, W %.12e, "
                  "|difference| %.3e\n",
                  name, n_grid, row_names[j], quadrature[j], window[j], error);
    }
    for (int site_index = 0; site_index < 2; ++site_index) {
      const double q = quadrature[site_index] + quadrature[site_index + 2];
      const double analytic = window[site_index] + window[site_index + 2];
      const double error = std::fabs(q - analytic);
      site_error = std::max(site_error, error);
      std::printf("[info] %s n_grid = %d %s site: Q %.12e, W %.12e, "
                  "|difference| %.3e\n",
                  name, n_grid, site_index == 0 ? "edge" : "bulk", q, analytic,
                  error);
    }
    return row_error;
  };

  std::array<double, 4> primary_values{};
  double primary_site_error = 0.0;
  const double primary_row_error =
      evaluate_grid(primary_grid, primary_values, primary_site_error);
  std::snprintf(buf, sizeof buf,
                "%s: fresh primary n_grid = %d, worst row %.3e and site %.3e "
                "(both bounds 1e-8)",
                name, primary_grid, primary_row_error, primary_site_error);
  check(primary_row_error <= 1e-8 && primary_site_error <= 1e-8,
        std::string(name) + " primary spectral quadrature, every row/site", buf);
  if (primary_row_error > 1e-8 || primary_site_error > 1e-8)
    return;

  std::array<double, 4> confirmation_values{};
  double confirmation_site_error = 0.0;
  const double confirmation_row_error = evaluate_grid(
      confirmation_grid, confirmation_values, confirmation_site_error);
  std::snprintf(buf, sizeof buf,
                "%s: fresh confirmation n_grid = %d, worst row %.3e and site "
                "%.3e (both bounds 1e-8)",
                name, confirmation_grid, confirmation_row_error,
                confirmation_site_error);
  check(confirmation_row_error <= 1e-8 && confirmation_site_error <= 1e-8,
        std::string(name) + " confirmation spectral quadrature, every row/site",
        buf);
  if (confirmation_row_error > 1e-8 || confirmation_site_error > 1e-8)
    return;

  double grid_delta = 0.0;
  for (int j = 0; j < 4; ++j)
    grid_delta = std::max(
        grid_delta, std::fabs(primary_values[j] - confirmation_values[j]));
  std::snprintf(buf, sizeof buf,
                "%s: max |Q_4097-Q_6144| over four rows %.3e (bound 1e-10)",
                name, grid_delta);
  check(grid_delta <= 1e-10,
        std::string(name) + " predeclared spectral grid independence", buf);
}

} // namespace

int main() {
  using namespace majorana;
  quadrature_correctness_gates();
  if (failures == 0) {
    run_case("topological", true, 2.0);
  } else {
    std::printf("[info] island follow-up grids skipped: analytic quadrature "
                "correctness failure\n");
  }
  if (failures == 0) {
    run_case("trivial", false, 6.0);
  } else {
    std::printf("[info] remaining island grids skipped by the pre-committed "
                "stop rule\n");
  }

  check(throws_invalid_argument(
            [] { chiral_pwave_island(IslandParams{0, 12, 1.0, 0.45, 2.0}); }),
        "Lx = 0 rejected", "invalid_argument");
  check(throws_invalid_argument(
            [] { chiral_pwave_island(IslandParams{12, 0, 1.0, 0.45, 2.0}); }),
        "Ly = 0 rejected", "invalid_argument");

  const IslandParams params;
  const CsrMatrix R = chiral_pwave_island(params);
  const LdosParams lp{16, island_spectral_bound(params), 0.0};
  check(throws_invalid_argument([&] { island_local_moments(R, R.n / 2, lp); }),
        "physical Nambu row outside R rejected", "invalid_argument");
  check(throws_invalid_argument([&] { island_site(params, params.Lx, 0); }),
        "site coordinate outside island rejected", "invalid_argument");

  std::printf("%s (%d failure%s)\n",
              failures == 0 ? "ALL CHECKS PASSED" : "FAILURES", failures,
              failures == 1 ? "" : "s");
  return failures == 0 ? 0 : 1;
}
