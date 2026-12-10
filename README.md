# kpm-majorana-ldos

A Kitaev chain is a minimal model of a topological superconductor. In its topological phase, an open chain supports Majorana modes localized at the two ends. One numerical signature is a zero-energy peak in the local density of states at an end site, without a matching peak in the bulk.

The local density of states, or LDOS, measures how much spectral weight a given site carries at each energy. This repository computes it with the Kernel Polynomial Method: a Chebyshev recurrence starts from one site, builds local moments, and reconstructs the spectrum with Jackson damping. Exact diagonalization provides an independent reference on smaller chains.

## Zero-mode check

At the model's exactly solvable sweet spot, `t=delta=1` and `mu=0`, the calculation on a 1,000-site chain with 4,000 moments shows:

- The end-site peak lies within one grid bin of zero energy.
- Its integrated weight matches the exact-diagonalization end-mode weight of `1/2` to `4.0e-9`, inside the `4.2e-9` resolution-derived bound.
- Bulk-site in-gap weight is `1.5e-10`, below the `2.5e-10` kernel-leakage bound.

Peak heights are resolution-dependent and are reported rather than treated as accuracy gates. Integrated weight and position carry the comparison.

## Across the phase transition

A 50-point chemical-potential sweep at `L=256` and 16,384 moments brackets the transition around `mu=2t`. The zero-mode peak is present for `mu<=1.8` and absent for `mu>=2.2`; the measured crossover bracket is **`[1.88, 2.06]`**, which contains `2t` with half-width `0.090` against the stated `0.10` resolution.

The same calculation sees the bulk gap closing, with its maximum signature at `mu*=1.98`. Across both end and bulk sites and all 50 points, the KPM result matches the exact-diagonalization-plus-kernel prediction to `7.6e-15`, against a `1e-9` bound.

An initial transition sweep failed the originally stated crossover half-width because an end-weight expectation was wrong by a factor of two. The expectation was derived again and corrected; no oracle-comparison tolerance was moved. The full calculations and all intermediate checks are in [DESIGN.md](DESIGN.md).

## Two-dimensional chiral p-wave island

R5 extends the calculation to an open `12 x 12` chiral p-wave BdG island. An exact real representation feeds the same KPM recurrence, while an independently assembled complex matrix provides the exact-diagonalization oracle.

At `t=1`, `delta=0.45`, and `mu=2`, six exact in-window states each carry at least `0.865545` of their weight on the perimeter. The KPM edge/bulk window-weight ratio is `114.732034`. The trivial control at `mu=6` has no exact in-window state, and every KPM row passes its exact kernel-leakage ceiling.

Window integration uses the exact cosine polynomial recovered from the LDOS samples. Independent degree-exactness pins pass, as do fresh 4,097- and 6,144-point grids at the unchanged `1e-8` row and site bounds. The original fixed-grid midpoint failure and the predeclared follow-up are recorded in [DESIGN.md](DESIGN.md).

## Build and test

This is a host-only C++20 project requiring CMake and Eigen3.

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
```

CTest has six targets covering the chain and exact reference, local moments, the zero-mode reconstruction, the transition sweep, the chiral island, and the scaffold contracts. Public headers are under `include/majorana/`.

## Scope

The Hamiltonians are mean-field Bogoliubov-de Gennes models with imposed pairing and open boundaries. These are spectral calculations, not self-consistent superconductivity calculations or topological-computing demonstrations. There is no braiding, fusion-rule, or Majorana-operator-algebra implementation.

[DESIGN.md](DESIGN.md) contains the Nambu conventions, exact references, resolution budgets, complete gate values, and the recorded failures and corrections.
