#pragma once

#include "majorana/kitaev.hpp"

#include <complex>
#include <cstddef>
#include <limits>

namespace majorana {

/// Open square-lattice chiral p-wave BdG island. The complex BdG blocks are
/// [[h, Delta], [-Delta*, -h^T]], with antisymmetric Delta. A forward x
/// pairing bond is -i*delta and a forward y pairing bond is -delta.
struct IslandParams {
  int Lx = 12;
  int Ly = 12;
  double t = 1.0;
  double delta = 0.45;
  double mu = 2.0;
};

inline int island_site(const IslandParams& p, int x, int y) {
  if (x < 0 || x >= p.Lx || y < 0 || y >= p.Ly)
    throw std::invalid_argument("island_site: coordinate out of range");
  return x + p.Lx * y;
}

/// Rigorous periodic-bulk spectral bound for the fixed-model hopping and
/// pairing terms. The open island is a principal submatrix in the Nambu
/// basis before realification, so the same bound applies to it.
inline double island_spectral_bound(const IslandParams& p) {
  const double normal = std::abs(p.mu) + 4.0 * std::abs(p.t);
  return std::sqrt(normal * normal + 8.0 * p.delta * p.delta);
}

/// Build the exact real symmetric representation
///   R = [[Re H, -Im H], [Im H, Re H]]
/// of the complex 2*Ns BdG matrix H. R has dimension 4*Ns. Each complex
/// eigenvalue is duplicated; island_local_moments applies the corresponding
/// one-half row-pair average. Open boundaries omit every exterior bond.
inline CsrMatrix chiral_pwave_island(const IslandParams& p) {
  if (p.Lx < 1 || p.Ly < 1)
    throw std::invalid_argument("chiral_pwave_island: Lx and Ly must be >= 1");
  const long long ns_ll = 1LL * p.Lx * p.Ly;
  if (ns_ll > std::numeric_limits<int>::max() / 4)
    throw std::length_error("chiral_pwave_island: lattice dimension overflows CSR");
  const int ns = static_cast<int>(ns_ll);
  const long long bonds = 1LL * (p.Lx - 1) * p.Ly +
                          1LL * p.Lx * (p.Ly - 1);
  if (4 * ns_ll + 16 * bonds > std::numeric_limits<int>::max())
    throw std::length_error("chiral_pwave_island: nnz overflows CSR");
  const int n = 2 * ns;

  using Row = std::vector<std::pair<int, double>>;
  std::vector<Row> rows(2 * n);
  auto emit_complex = [&](int row, int col, const std::complex<double> z) {
    if (z.real() != 0.0) {
      rows[row].emplace_back(col, z.real());
      rows[row + n].emplace_back(col + n, z.real());
    }
    if (z.imag() != 0.0) {
      rows[row].emplace_back(col + n, -z.imag());
      rows[row + n].emplace_back(col, z.imag());
    }
  };

  for (int s = 0; s < ns; ++s) {
    emit_complex(s, s, {-p.mu, 0.0});
    emit_complex(ns + s, ns + s, {p.mu, 0.0});
  }

  auto emit_bond = [&](int s, int u, bool x_bond) {
    emit_complex(s, u, {-p.t, 0.0});
    emit_complex(u, s, {-p.t, 0.0});
    emit_complex(ns + s, ns + u, {p.t, 0.0});
    emit_complex(ns + u, ns + s, {p.t, 0.0});

    const std::complex<double> pairing =
        x_bond ? std::complex<double>{0.0, -p.delta}
               : std::complex<double>{-p.delta, 0.0};
    emit_complex(s, ns + u, pairing);
    emit_complex(u, ns + s, -pairing);
    emit_complex(ns + s, u, -std::conj(pairing));
    emit_complex(ns + u, s, std::conj(pairing));
  };

  for (int y = 0; y < p.Ly; ++y) {
    for (int x = 0; x < p.Lx; ++x) {
      const int s = x + p.Lx * y;
      if (x + 1 < p.Lx)
        emit_bond(s, s + 1, true);
      if (y + 1 < p.Ly)
        emit_bond(s, s + p.Lx, false);
    }
  }

  CsrMatrix R;
  R.n = 2 * n;
  R.row_ptr.reserve(R.n + 1);
  R.row_ptr.push_back(0);
  for (Row& row : rows) {
    std::sort(row.begin(), row.end(), [](const auto& a, const auto& b) {
      return a.first < b.first;
    });
    for (const auto& entry : row) {
      R.col_idx.push_back(entry.first);
      R.values.push_back(entry.second);
    }
    R.row_ptr.push_back(R.nnz());
  }
  return R;
}

/// Complex-Nambu-row local moments from the exact real representation.
/// site is a row of the original 2*Ns matrix, not a row of R. The returned
/// moments are [mu^R(site) + mu^R(site + 2*Ns)]/2.
inline std::vector<double> island_local_moments(const CsrMatrix& R, int site,
                                                const LdosParams& p) {
  if (R.n < 2 || R.n % 2 != 0)
    throw std::invalid_argument(
        "island_local_moments: R must have an even, nonzero dimension");
  const int n = R.n / 2;
  if (site < 0 || site >= n)
    throw std::invalid_argument("island_local_moments: Nambu row out of range");
  const std::vector<double> real = local_moments(R, site, p);
  const std::vector<double> imag = local_moments(R, site + n, p);
  std::vector<double> out(real.size());
  for (std::size_t m = 0; m < out.size(); ++m)
    out[m] = 0.5 * (real[m] + imag[m]);
  return out;
}

} // namespace majorana
