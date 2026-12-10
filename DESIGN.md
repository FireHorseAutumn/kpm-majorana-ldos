# DESIGN.md — kpm-majorana-ldos

Design record for Kitaev-chain edge LDOS and the zero-mode peak by KPM.
R5 is green (2026-12-09) after the separately pre-committed
grid/quadrature follow-up in section 9.7. The original 5/6 record remains
section 9.6. Exact cosine-polynomial integration at fresh grids 4097 and
6144 passes every row/site at 1e-8, with worst errors below 8.4e-16 and
cross-grid differences below 4.6e-16. Full CTest passes 6/6; no model,
physics/oracle gate, or acceptance bound moved.
Status: R4 done (2026-11-05) — the transition sweep passes at L = 256,
t = delta = 1, mu across 2t on 50 points (0.0:0.1:3.0 coarse,
1.82:0.02:2.18 fine), window |E| <= 0.05 at n_cheb = 16384 (broadening
<= 1.04e-3 = window/48). Peak present for mu <= 1.8 (min window weight
0.095, the exact (1 - r^2)/2 row-0 pair weight, pin 0.05), absent for
mu >= 2.2 (under exact kernel-leakage ceilings); crossover bracket
[1.88, 2.06] contains 2t, half-width 0.090 vs the hard-derived 0.10
resolution; bulk gap closing visible in the same window (7.8e-3 at
mu = 2t vs <= 5.7e-10 open-side; argmax mu* = 1.98, bound 0.05). Kill 2
cross-gate 7.6e-15 over both rows and all points (bound 1e-9). The
first run failed the half-width as first stated (0.075): a factor-2
error in the header's end-weight expectation, confirmed by the ED
column and re-derived hard; no oracle-comparison bound moved (record
in the test_r4.cpp header). R3 done (2026-11-05) — the full pipeline is implemented and no
stubs remain. The R3 gates pass at L = 1000, sweet spot, n_cheb = 4000:
end-site peak weight |W_end - w_ED| = 3.9975e-9 against a pin of
4.2433e-9 computed from the kernel arithmetic and the ED oracle before
the KPM moments ran (w_ED = 1/2, the R1 exact end Majoranas; the pin
is the known broadening 1 - K(0) = 8.14e-9 halved, plus the bulk-band
kernel leakage 1.46e-10, plus 1e-10 roundoff); bulk-site in-gap weight
1.457e-10 against the pinned leakage bound 2.457e-10; the end-site peak
sits within one grid bin of E = 0 (2.7e-4 against 8.1e-4). Heights are
resolution-limited and reported, never gated: zero peak 90.61 vs bulk
band 64.08 on the end site; the bulk site is flat at zero inside the
gap. The carried R2 gate landed at L = 32: row-summed LDOS vs the ED
histogram, L1 = 0.115678 (off-sweet) and 0.293400 (trivial) against
pins of L1(ED-moments reconstruction) + 1e-6. R2 (2026-11-05):
local_moments; cross-gate passed at L = 32, t = 1: worst linf
2.275e-14 (bound 1e-13) over all 64 rows and n <= 16 across three
parameter sets (sweet; delta = 0.8, mu = 0.5; mu = 3). The gate sits
at n_cheb = 16 because the FP64 cross-check roundoff grows linearly in
the moment index (sweet chain: 5.9e-14 at n = 64, 9.8e-13 at n = 1024)
— the tolerance is pre-committed, the moment count is not. R1
(2026-11-04): the chain builder and the Eigen ED oracle; gates passed
at L = 32, t = 1: PHS worst 1.2e-14 (bound 1e-12); two exact zero
modes at the sweet spot, |E| <= 4.4e-17, end-site weight
1 - 4.4e-16 (bound 1e-12); min|E| = 1.0239 at mu = 3 against the bulk
gap; Tr H = 0 exactly (bound 1e-13). The gap bound is derived from the
built chain's Bloch Hamiltonian — E(k) = ±sqrt((2t cos k + mu)^2 +
4 delta^2 sin^2 k), which at delta = t is monotonic in cos k with the
minimum at k = pi, giving E_gap = |mu - 2t| = 1 — not quoted from the
section 7 sources, which remain unread. The open chain misses k = pi
and sits 2.4% above the bound. This note fixes the scope, the oracles,
the rung decomposition with pre-committed gates, and the kill criteria,
so each rung starts in five minutes.

Ordering: third of the three KPM extensions — the for-fun one, and the
cheapest physics in the portfolio (section 5).

## 1. Physics scope

Kitaev chain: spinless fermions on L open sites, hopping t, imposed
p-wave pairing Delta, chemical potential mu. Mean-field BdG, a 2L x 2L
Nambu matrix, open boundaries. The topological phase carries unpaired
Majorana end modes; the trivial phase does not. The computed objects are
local densities of states: at the end sites and at bulk sites, by KPM
with site start vectors — local moments mu_n(i) = <e_i|T_n(H')|e_i>,
deterministic, no stochastic trace.

The figure the rungs build toward: end-site LDOS in the topological
phase showing a zero-energy peak that bulk-site LDOS does not.

Exact anchors, to verify from Kitaev's paper (section 7) before any
number quotes them: topological for |mu| < 2t and trivial above; the
bulk gap closes at |mu| = 2t; the sweet spot Delta = t, mu = 0, where
the zero mode sits exactly on the end sites; away from the sweet spot
the end modes split by ~e^{-L/xi} with localization length xi.

## 2. Oracles

1. **Exact diagonalization.** Dense ED (Eigen) of the 2L matrix. L = 512
   is a 1024 x 1024 dense solve — cheap on host. The oracle for spectra
   and eigenvectors at every gated size.
2. **Analytic end-mode signature.** At the sweet spot the zero mode is
   exact: E = 0, weight fully on the end sites. Away from it:
   localization length xi and splitting ~e^{-L/xi}. The bulk gap closing
   at |mu| = 2t. All to verify from section 7 before use.
3. **Particle-hole symmetry.** The BdG spectrum is symmetric about 0
   exactly — the cheapest gate, run first.

## 3. Rungs and gates

Each rung is one sitting. Gates are pre-committed; tolerances are not
adjusted after a run.

- **R1 — chain builder + ED oracle (host).** `kitaev_chain` and
  `exact_eigenvalues`. Gates at L = 32, t = 1: PHS
  max|E_k + E_{2L-1-k}| < 1e-12; at the sweet spot (Delta = 1, mu = 0) a
  zero mode with |E| < 1e-12 whose weight on the two end sites is
  >= 1 - 1e-12; in the trivial phase (mu = 3) the minimum |E| bounded
  away from 0 by the analytic bulk gap, the bound pinned from the source
  at R1; Tr H = 0 to 1e-13.
- **R2 — local-moment machinery (host).** `local_moments` from the start
  vector e_i. Gates at L = 32: moments against the ED-derived local
  moments sum_k |psi_k(i)|^2 T_n(E'_k), linf < 1e-13; LDOS summed over
  all 2L rows equals the total DOS, gated against the ED histogram under
  the kpm-tightbinding L1 regression discipline.
- **R3 — the zero-mode figure (host).** L ~ 1000, n_cheb of a few
  thousand — 1D, seconds. Gates: the end-site LDOS peak sits within one
  grid bin of E = 0; the integrated peak weight matches the ED zero-mode
  end weight within a pre-committed bound — the Jackson kernel broadens
  the delta into a known shape, so weight is gated and height is
  reported as resolution-limited, never gated; bulk-site LDOS weight
  inside the gap stays below the leakage bound computed from the kernel
  at the chosen n_cheb.
- **R4 — the transition sweep (host).** mu swept across 2t at fixed
  t = Delta. Gates: the zero-mode peak is present for |mu| < 2t and
  absent above, the crossover located within the stated resolution; the
  bulk gap closing is visible within the same resolution.
- **R5: 2D island (green 2026-12-09):** a small open chiral p-wave BdG
  island with dispersive edge modes. All physics and KPM/oracle gates pass.
  The original 4096 midpoint quadrature failed at 9.536e-4; the authorized
  section 9.7 follow-up used exact cosine-polynomial integration at fresh
  grids 4097 and 6144 and passed every row/site at the unchanged 1e-8
  bound. Full CTest passes 6/6. Host only.

## 4. Kill criteria

- **Kill 1 — resolution vs splitting.** Away from the sweet spot the end
  modes split by ~e^{-L/xi}; below the KPM resolution a "zero mode" is
  indistinguishable from a split pair. If the interesting mu regime puts
  the splitting below resolution at achievable (L, n_cheb), the claim
  closes to "zero mode resolved at the sweet spot," recorded plainly
  with the resolution budget.
- **Kill 2 — oracle disagreement.** ED and KPM disagree beyond the
  pre-committed tolerance and no bug is found: stop. No tolerance
  tuning.
- **Scope guard.** Braiding, fusion rules, Majorana-operator algebra: a
  different repo, if ever. This one computes LDOS.

## 5. Cost notes

The cheapest physics in the portfolio. 1D, 2L dimension, a CSR with a
handful of diagonals: L = 1000 with 4000 moments is seconds of host
time, one start vector, no stochastic average. R1–R4 are one sitting
each. No GPU rung is planned for 1D.

## 6. Relationship to kpm-tightbinding

Reuses its core: the KPM recurrence, the Jackson machinery, the CSR
contract. LDOS replaces the stochastic trace with site start vectors — a
small extension of that core's pattern, not a new method. Same stance as
the sibling designs: nothing copied, vendored, or modified there.
`majorana::CsrMatrix` carries the same layout. R1 decision
(2026-11-04): no integration yet — R1 is the chain builder plus the
Eigen ED oracle and touches nothing in the KPM core, so there is no
surface to depend on or reimplement. The choice binds at R2, when
`local_moments` needs the recurrence: default a CMake build dependency
against a pinned kpm-tightbinding commit, fallback a local
reimplementation of the small CSR surface under cross-gate. That repo is
never modified by this work. R2 decision (2026-11-05): the blocker the
bdg sibling recorded applies unchanged — that repo's CMake forces CUDA
(project(... CXX CUDA), find_package(CUDAToolkit REQUIRED)) and exports
nothing (no install/export), so neither find_package nor FetchContent
is usable from this host-only build. The fallback is in effect:
`majorana::CsrMatrix` stays layout-identical and the recurrence is
local, under the ED cross-gate. kpm-tightbinding HEAD at decision time:
c596c86a0e343be25e735a8be2433ee163ac0809, read-only and unmodified.
The integration decision is deferred, not made.

## 7. Primary sources needed before physics claims

To fetch and verify before any number derived from them is quoted:

- Kitaev, *Unpaired Majorana fermions in quantum wires*, Phys. Usp. 44,
  131 (2001) — the phase boundary, the sweet spot, the localization
  length. The section 1 anchors are placeholders until this is on hand
  and read.
- Weisse, Wellein, Alvermann, Fehske, *The kernel polynomial method*,
  Rev. Mod. Phys. 78, 275 (2006) — the local-moment/LDOS conventions
  and the kernel-resolution bounds.
- A standard BdG reference for the Nambu conventions (shared with the
  kpm-bdg reading list).

## 8. Honest limitations

Mean-field, noninteracting, imposed pairing. No braiding, no fusion, no
topological-computation claim. Open chains and, in R5, one open island; ED
gates at moderate L; the chain zero-mode claim is exactly as strong as the
resolution budget of section 4, and the island claim as strong as section 9.

## 9. R5 pre-execution contract: a 2D chiral p-wave island

Opened 2026-12-09. This section was written before
the R5 source and before any R5 numerical run. The minimal artifact is one
fixed host-side island and its exact-oracle test, not a parameter sweep, a
transition locator, or a performance result.

### 9.1 Model and boundary conditions

Use spinless fermions on an Lx by Ly square lattice, with row-major site
s = x + Lx*y, Ns = Lx*Ly, and lattice constant one. Both x and y are open;
every bond leaving the rectangle is omitted. The Nambu basis is
(c_0, ..., c_Ns-1, c_0^dagger, ..., c_Ns-1^dagger), and the complex BdG
matrix is

  H = [[h, Delta], [-Delta^*, -h^T]],

with h real symmetric and Delta antisymmetric. On-site h_ss = -mu. Every
nearest-neighbor normal bond has h_su = h_us = -t. For a forward x bond,
Delta_su = -i delta and Delta_us = +i delta; for a forward y bond,
Delta_su = -delta and Delta_us = +delta. These real-space conventions give
the periodic-bulk Bloch matrix

  Delta(k) = 2 delta[sin(kx) - i sin(ky)],
  h(k) = xi(k) tau_z + 2 delta sin(kx) tau_x
                     + 2 delta sin(ky) tau_y,
  xi(k) = -mu - 2t[cos(kx) + cos(ky)],
  E(k) = +-sqrt(xi(k)^2 + 4 delta^2[sin^2(kx) + sin^2(ky)]).

The open matrix remains particle-hole symmetric. The periodic Bloch matrix
is an analytic bulk oracle only; no periodic direction is introduced into
the island.

The fixed parameters are Lx = Ly = 12, t = 1, delta = 0.45. The
topological case is mu = 2 and the trivial control is mu = 6.
[Szpara, Glodzik, and Sedlmayr](https://arxiv.org/abs/2512.15417), Eq. 6
and the parameter list in Eq. 7, explicitly identify
(delta/J, mu/J) = (0.45, 2) as a unit-Chern phase with chiral edge modes
and (0.45, 6) as nu = 0; the sign of the Chern number is
convention-dependent and is not an R5 output.
[Read and Green](https://arxiv.org/abs/cond-mat/9906453), Phys. Rev. B 61,
10267 (2000), supply the primary weak-pairing/strong-pairing topological
distinction and edge-state context.
R5 claims only the fixed lattice phases above, not a new phase diagram.

Unlike R1-R4's isolated end modes, a chiral 2D edge mode disperses around
the perimeter. The observable is excess in-gap edge LDOS, not a quantized
zero-energy peak, a Majorana count, a chirality measurement, or a
finite-size estimate of the Chern number.

### 9.2 Exact real representation and independent ED oracle

The chiral pairing is complex, while the audited R1-R4 recurrence is real.
Do not alter that recurrence. For complex matrix dimension n = 2*Ns, build
the exactly equivalent real symmetric matrix

  R = [[Re H, -Im H], [Im H, Re H]],  dimension 2*n = 4*Ns.

Every complex eigenvalue occurs twice in R. For physical Nambu row q,
define the averaged moments

  mu_m(q) = [mu_m^R(q) + mu_m^R(q+n)]/2.

The spectral representation of R shows that this equals the original
complex local moment <q|T_m(H/a)|q>; in particular mu_0 = 1, not 2. Thus
`local_moments`, `jackson_kernel`, and `ldos` keep their established
behavior, and two real recurrences reconstruct one complex Nambu row.
The CSR columns are sorted and emitted in a fixed order. This
representation doubles the sparse dimension but introduces no numerical
approximation.

The R5 test independently assembles a dense Eigen::MatrixXcd directly
from the real-space definition and diagonalizes it with
SelfAdjointEigenSolver. It does not use the production builder or the
realified eigensystem as its oracle. At the fixed size the complex matrix
is 288 by 288 and R is 576 by 576.

### 9.3 Bulk gaps, spectral bounds, and window

For either case b = 0 and the rigorous spectral bound is

  a = sqrt((|mu| + 4t)^2 + 8 delta^2),

because |xi| <= |mu| + 4t and sin^2(kx) + sin^2(ky) <= 2. This gives
a = sqrt(37.62) at mu = 2 and a = sqrt(101.62) at mu = 6.

At mu = 2, t = 1, the bulk gap is exactly 2 delta = 0.9 for
|delta| <= 1. To derive this, put u = cos(kx), v = cos(ky), S = u+v, and
Q = u^2+v^2, so E^2/4 = (1+S)^2 + delta^2(2-Q). For S in [-2,0],
Q <= 1+(1+S)^2, hence E^2/4 >= delta^2 + (1-delta^2)(1+S)^2 >= delta^2.
For S in [0,2], Q <= 1+(1-S)^2 and
E^2/4 >= 1 + 2(1+delta^2)S + (1-delta^2)S^2 >= 1. The lower value 2 delta
is attained where {u,v} = {0,-1}, so it is not merely a loose bound. At
mu = 6, |xi| >= 2, with equality at kx = ky = pi, so the bulk gap is 2.

The fixed in-gap window is |E| <= E_win = 0.25. It is at or below gap/3 in
the topological case and gap/8 in the trivial case. There are no bulk states
in this window; all topological in-window states in the exact island
oracle must pass the boundary-localization gate below.

Use n_cheb = 2048 and the existing Jackson resolution scale
dE_KPM = pi*a/n_cheb. The two values are approximately 0.00941 and 0.01546;
the measured ratios E_win/dE_KPM = 26.571171 and 16.167039 pass the
pre-committed hard gate >= 16 in both cases. The gate is
checked before any high-order recurrence. For scale only, the primary
model paper reports v_F about 0.896 at the topological parameters; at
perimeter 4(L-1) = 44, 2*pi*v_F/perimeter is about 0.128. R5 does not gate
this estimate: exact ED, not a continuum level-spacing approximation,
determines the actual finite-island levels.

### 9.4 Oracle, bulk-versus-edge, and machinery gates

The representative edge site is (0,Ly/2) and the bulk site is
(Lx/2,Ly/2). Site LDOS always means the sum of electron and hole Nambu
rows. The perimeter set contains every site with x = 0, x = Lx-1, y = 0,
or y = Ly-1.

All numerical bounds in this subsection are pre-committed. In the test,
all ED+kernel predictions and leakage ceilings are formed before the
n_cheb = 2048 moments are computed.

1. **Construction and PHS.** Maximum absolute error between the densified
   production R and the realification of the independent complex H is at
   most 1e-14 in both phases. Complex ED PHS max|E_k+E_(n-1-k)| and |Tr H|
   are each below 1e-12. The exact eigenvalues satisfy max|E/a| < 1.
2. **Low-order moments.** At n_cheb = 16, compare recurrence and complex-ED
   moments on the edge and bulk electron and hole rows in both phases.
   The linf bound is 1e-13. This tests the realification factor as well as
   all four BdG blocks without using high-order moment roundoff as a gate.
3. **Topological ED physics.** At least two exact eigenstates lie in the
   window. Every in-window eigenstate must have at least half its total
   electron-plus-hole weight on perimeter sites (perimeter weight >= 0.5).
   The raw ED in-window edge-site weight must be at least 1e-4 and at least
   twice the bulk-site weight. Half weight is the definition of majority
   boundary localization; 1e-4 is an intentionally weak nonzero floor,
   more than four decades below the maximum electron-plus-hole site weight
   of 2, and the factor two is the minimal nontrivial edge/bulk contrast.
4. **Trivial ED control.** No exact eigenvalue lies in the window.
5. **Kill 2 machinery cross-gate.** For each representative electron and
   hole row, W_pred = sum_k |psi_k(q)|^2 K(E_k/a), where K is the exact
   Jackson-window capture from the R3 derivation. The absolute difference
   between KPM and W_pred is at most 1e-9 in both phases. At n_cheb = 2048,
   the established linear moment-roundoff scale and the window
   coefficient l1 norm leave more than an order of magnitude below this
   bound; it is not fitted to an R5 output.
6. **Topological KPM edge/bulk gates.** The KPM edge-site window weight is
   at least 1e-4 and at least twice the KPM bulk-site window weight. This
   is a direct output gate in addition to the per-row oracle cross-gates.
7. **Trivial KPM control.** Each representative Nambu-row window weight is
   bounded by the exact leakage ceiling sum_k |psi_k(q)|^2 |K(E_k/a)| +
   1e-9. This is valid even if a numerical Jackson sidelobe is negative;
   no fixed arbitrary tiny DOS value replaces the kernel calculation.
8. **Independent reconstruction path.** At n_grid = 4096, the midpoint
   quadrature of `ldos` over the window agrees with the analytic moment
   window weight to 1e-8 for the edge and bulk sites in both phases.
   Peak heights and positions are informational only: the edge states are
   dispersive, and no zero-peak gate is physically appropriate.
9. **Reproducibility.** Repeating the topological edge-electron recurrence
   in the same binary must give bitwise-identical moments. There is no RNG,
   stochastic trace, input file, wall-clock-dependent branch, or generated
   data artifact. Fixed dimensions, row ordering, parameters, grid, and
   kernel fully specify the run; cross-platform claims are tolerance-based,
   not bitwise.

### 9.5 Finite-size scope and kill criteria

L = 12 is the artifact, not a thermodynamic-limit extrapolation. Its
representative bulk site is five to six lattice spacings from the open
edges, and the exact oracle checks that the observed in-window support is
boundary-dominated. No L or
mu sweep is part of this rung. A future L = 16 confirmation would need its
own pre-committed gate set and is not a remedy for a failed L = 12 gate.

- If construction, PHS, low-order moments, or a window cross-gate exceeds
  its bound, stop as an implementation/oracle failure. No tolerance moves.
- If the exact topological island lacks two in-window states, majority
  perimeter localization, or the pre-committed edge/bulk contrast, R5
  fails as a finite-size research lead at these parameters. Report the
  negative result; do not scan mu, delta, or L for a passing picture.
- If the trivial control has an in-window state or exceeds a leakage
  ceiling, stop; the control or the resolution budget is wrong.
- If E_win/dE_KPM < 16 or the analytic gap inequalities fail, do not start
  the high-order recurrence.
- A GPU is not justified for one 576-row real sparse problem whose oracle
  is a 288-row dense complex solve. R5 contains no GPU code or timing claim.
  Reconsider only for a separately approved larger 2D
  question with host profiling that identifies the recurrence as the
  bottleneck.

## 9.6 R5 run record (2026-12-09)

Configure, build, focused R5, and full CTest ran under
`systemd-run --user --scope -p MemoryMax=20G`. The build had zero warnings.
The delivered model, controls, bounds, windows, moment count, and grid were
unchanged. The physics result is positive, but R5 acceptance is red: the
pre-committed topological quadrature gate fails. No assertion was demoted.

- **Construction and spectra, both phases:** R has dimension 576 and nnz =
  4800, exactly as derived. Realification, R symmetry, and complex-H
  Hermiticity errors are all exactly 0. At mu = 2, a = 6.1335144900782614,
  PHS = 1.128e-13, max|E/a| = 0.96040917401465675, and min|E| = 0.051973.
  At mu = 6, a = 10.080674580602233, PHS = 3.162e-13, max|E/a| =
  0.98086921377501468, and min|E| = 2.133163. Tr H = 0 in both cases.
  These pass the 1e-12 PHS/trace and strict rescaling gates.
- **Resolution and low-order moments:** E_win/dE_KPM = 26.571171
  (topological) and 16.167039 (trivial), both >= 16. E_win/(bulk gap) =
  0.277778 <= 1/3 and 0.125000 <= 1/8. The four-row n_cheb = 16 moment
  linf is 2.506e-14 and 3.141e-14, both < 1e-13.
- **Topological ED physics:** six states lie in the window; every one has
  perimeter weight at least 0.865545. Raw edge/bulk site weights are
  9.216361e-2 and 7.885963e-4, ratio 116.870460. This passes the >= 2
  states, >= 0.5 perimeter, >= 1e-4 edge floor, and >= 2 edge/bulk gates.
- **Topological KPM:** edge/bulk window weights are 7.792794409029e-2 and
  6.792169676313e-4, ratio 114.732034. Electron and hole edge-row weights
  are each 3.896397204515e-2; bulk electron and hole KPM weights are both
  3.396084838156e-4 (bulk-hole W_pred = 3.396084838157e-4). Worst |W-W_pred| = 3.539e-16
  against 1e-9, and the direct edge floor and factor-two contrast pass.
- **Trivial control:** ED has zero in-window states. KPM edge/bulk site
  weights are 1.566262444872e-9 and 2.550254823001e-9. Worst
  |W-W_pred| = 5.791e-18 against 1e-9. The worst W minus exact leakage
  ceiling is -1.000e-9 (ceiling 1.783e-9), so all four leakage gates pass.
- **Quadrature, the unresolved gate:** topological worst error is
  9.536e-4 > 1e-8; trivial worst error is 2.256e-11 < 1e-8. Topological
  edge and bulk errors are respectively 9.536e-4 and 7.330e-6. ED-derived
  moments reconstruct the same grid and reproduce the same errors; the
  edge ED-moment analytic weight differs from the direct ED+kernel oracle
  by only 2.776e-17 (bulk 4.348e-17), and KPM versus ED-reconstructed LDOS
  linf is 1.403e-11 (bulk 1.169e-10). The recurrence, realification, and
  `ldos` normalization therefore agree; the fixed-grid quadrature does not
  meet its pre-committed accuracy budget.
- **Diagnostic not retained:** replacing whole-cell selection by exact
  cell/window overlap at the unchanged n_grid reduced the topological edge
  and bulk errors to 2.527e-5 and 1.943e-7, still red against 1e-8. This
  was not a green implementation fix, so the delivered helper and assertion
  were restored unchanged. No higher grid, looser tolerance, alternative
  quadrature, or parameter scan was attempted.
- **Reproducibility and contracts:** the topological edge-electron moment
  sequence repeats bitwise. Lx = 0, Ly = 0, an out-of-range physical Nambu
  row, and an out-of-range site coordinate all throw as required.
- **Full suite and host-cost conclusion:** focused R5 reproduces the one
  failure. Full standard CTest is 5/6 in 22.48 s: stub, R1, R2, R3
  (5.12 s), and R4 (16.73 s) pass; R5 (0.54 s) fails only quadrature.
  R1-R4 behavior is preserved. The measured 0.54 s host CTest entry gives
  no computational justification for a GPU port; it is an elapsed
  correctness-test time, not a performance benchmark.

**Open disposition:** either record R5 as a negative fixed-grid
quadrature-budget result and close it, or authorize a new follow-up with a
fresh pre-committed grid/quadrature contract. The physics results above are
verified facts at L = 12; R5 is not a green accepted rung while the original
assertion remains red.

## 9.7 Grid/quadrature follow-up: pre-evaluation protocol (2026-12-09)

This follow-up was pre-committed after the 5/6 result above. The protocol was
written before any new grid or quadrature configuration was built or run.
Section 9.6 is retained verbatim as the original negative record. The model,
controls, spectral bounds, E_win, n_cheb, physics gates, oracle gates, and
1e-8 quadrature acceptance bound are fixed. No scan-to-green is permitted.

### 9.7.1 Calibration and error mechanism

Let M = n_grid, h = pi/M, and theta_j = (j+1/2)h. The original helper sums
whole h-cells whose centers lie inside the energy window. At each window
edge, replacing the true boundary by a cell boundary moves the integration
domain by up to h/2. For a smooth nonzero integrand this produces an O(h) =
O(M^-1) error. The recorded topological edge error at M = 4096 is
9.536e-4, corresponding to the scale E*M = 3.906. This is a mechanism-based
scale, not a fitted convergence claim.

The already-run, reverted exact-cell-overlap diagnostic removes that leading
domain error. Its remaining interior midpoint error is O(h^2) = O(M^-2).
Its unchanged-grid topological edge error 2.527e-5 gives the scale
E*M^2 = 423.960. If that same scale held, reaching 1e-8 would require
M >= sqrt(423.960/1e-8) = 205903 before any safety margin. Only these two
existing measurements are used for calibration; no fresh midpoint or overlap
point will be run to test that extrapolation.

The more important fact is already in `ldos`: after multiplication by
a*sin(theta), each grid value is a sample of the finite cosine polynomial

  f(theta) = a sin(theta) rho(a cos theta)
           = A_0 + sum_{n=1}^{N-1} A_n cos(n theta),  N = n_cheb = 2048.

Thus grid refinement need not approximate this function. For M >= N, the
midpoint samples determine it exactly. The follow-up will recover its cosine
coefficients from the LDOS grid alone and analytically integrate that
polynomial over the exact window. There is then no systematic h or h^2
quadrature residual: all grids satisfying M >= N have the same mathematical
integral, and only floating-point evaluation error remains.

### 9.7.2 Fixed implementation

The implementation is fixed now as follows; no other quadrature will be
substituted after evaluation.

1. Reverse the ascending-energy `ldos` output into ascending-theta samples
   f_j and verify each energy against a*cos(theta_j).
2. Using only those samples and the known maximum degree N-1, compute the
   midpoint discrete cosine transform

     A_0 = (1/M) sum_j f_j,
     A_n = (2/M) sum_j f_j cos(n theta_j),  1 <= n <= N-1.

   Cosines are generated by the three-term recurrence, not by n*acos at each
   point. All transform and integration accumulators use long double; the
   input LDOS values remain the unchanged FP64 `ldos` output.
3. For theta limits alpha < beta, analytically integrate the recovered
   polynomial:

     I = A_0 (beta-alpha)
         + sum_{n=1}^{N-1} A_n [sin(n beta)-sin(n alpha)]/n.

   The R5 wrapper uses alpha = acos(E_win/a), beta = pi-alpha. This uses no
   call to `window_weight`, `kpm_window_weight`, or the ED eigenvectors, so
   it remains an independent grid-to-window path.

The primary/final fresh grid is M = 4097 = 2N+1. A second fresh grid
M = 6144 = 3N is the grid-independence confirmation. Both satisfy the exact
representation condition M >= N. The lower-cost 4097 grid is final if both
pass; 6144 is not a fallback selected after a failure.

### 9.7.3 Independent correctness pins, declared before use

The quadrature must pass these analytic pins before any fresh island grid is
evaluated:

- **General-window degree-exactness pin:** M = 8, maximum degree 7, a fixed
  cosine polynomial including constant, odd, even, and highest-degree modes,
  integrated over the non-symmetric interval [0.37, 2.41]. The independently
  evaluated sine/cosine antiderivative must agree to 1e-12.
- **LDOS-wrapper pin:** M = 17, maximum degree 16, a = 2.5, E_win = 0.9,
  with a fixed cosine polynomial converted to (E,rho) samples in the same
  ascending-energy order as `ldos`. The wrapper must recover the independent
  analytic symmetric-window integral to 1e-12. This pins energy ordering,
  the a*sin(theta) factor, DCT normalization, and window limits.
- The wrapper rejects M < N and malformed grid sizes. A correctness failure
  skips both island follow-up grids and leaves R5 red.

### 9.7.4 Fresh configurations, predictions, and acceptance

All four representative Nambu rows (edge/bulk, electron/hole) in both phases
are gated individually, as well as the two electron-plus-hole site sums.
The acceptance bound remains |Q-W| <= 1e-8 for every row and site.

| Order | Configuration | Pre-committed prediction and action |
|---|---|---|
| 1 | Analytic pins M = 8,17 | Both errors <= 1e-12; otherwise stop before island grids. |
| 2 | Fresh primary/final M = 4097 | Every row and site passes <= 1e-8; exact-grid mathematics predicts roundoff-only error. If any fails, stop and do not run 6144. |
| 3 | Fresh confirmation M = 6144 | Every row and site passes <= 1e-8, and each row's absolute 4097-versus-6144 difference is <= 1e-10. If any fails, stop. |

No additional grid is authorized by this protocol. The 1e-10 cross-grid
check pins the predicted grid independence; it does not replace or loosen
the 1e-8 acceptance gate. A prediction failure is reported as such, without
editing this section to fit the result.

### 9.7.5 Computational budget and stop rule

The two island grids require 8*(4097+6144)*2048 = 167788544 LDOS recurrence
evaluations and the same order of long-double cosine-transform products.
Only one LDOS grid is stored at a time (about 98 KiB at M = 6144), alongside
the existing small dense ED matrices. This is below 1 GiB by a wide margin
and comfortably inside the 20 GiB scope. By contrast, the calibrated overlap
scale already calls for M = 205903 before margin, with 8*M*N evaluations;
a million-point safety run would exceed 1.6e10 LDOS evaluations. Exact
polynomial integration is therefore the smaller a priori budget, not a
post-hoc faster route to green.

Configure, build, focused R5, and full CTest will run under
`systemd-run --user --scope -p MemoryMax=20G`. After the analytic pins, any
failure at 4097 stops before 6144; any failure at 6144 stops the follow-up.
Only if both fresh configurations pass will the full standard CTest be run
and required to pass 6/6 on the final tree. There is no runtime target,
performance claim, or GPU work.

### 9.7.6 Follow-up measured result: R5 green

Every pre-committed prediction passed on its first evaluation. No additional
grid was tried and no implementation bug was exposed. The 1e-8 acceptance
bound is unchanged, and the original negative record in section 9.6 remains
part of the artifact.

**Independent correctness pins.** The M = 8, degree-7 non-symmetric-window
pin and the M = 17, degree-16 LDOS-wrapper pin both report 0.000e+00 error
against their 1e-12 bounds. The n_grid < n_cheb and malformed-grid rejection
checks also pass. Only then were the two fresh island grids evaluated.

**Topological island.** The measured quadrature Q and |Q-W| for every
previously gated Nambu row and both electron-plus-hole sites are:

| Quantity | Q at 4097 | Error at 4097 | Q at 6144 | Error at 6144 |
|---|---:|---:|---:|---:|
| Edge electron | 3.896397204515e-2 | 1.388e-17 | 3.896397204515e-2 | 4.302e-16 |
| Bulk electron | 3.396084838159e-4 | 2.583e-16 | 3.396084838159e-4 | 2.529e-16 |
| Edge hole | 3.896397204515e-2 | 5.551e-17 | 3.896397204515e-2 | 4.025e-16 |
| Bulk hole | 3.396084838159e-4 | 2.561e-16 | 3.396084838159e-4 | 2.546e-16 |
| Edge site | 7.792794409029e-2 | 5.551e-17 | 7.792794409029e-2 | 8.327e-16 |
| Bulk site | 6.792169676318e-4 | 5.143e-16 | 6.792169676318e-4 | 5.074e-16 |

Worst row/site errors are 2.583e-16 / 5.143e-16 at 4097 and 4.302e-16 /
8.327e-16 at 6144, all far below 1e-8. Maximum per-row |Q_4097-Q_6144| is
4.580e-16, below the predeclared 1e-10 grid-independence bound.

**Trivial island.** All corresponding gates also pass:

| Quantity | Q at 4097 | Error at 4097 | Q at 6144 | Error at 6144 |
|---|---:|---:|---:|---:|
| Edge electron | 7.831314006000e-10 | 1.768e-16 | 7.831314012533e-10 | 1.775e-16 |
| Bulk electron | 1.275127448788e-9 | 3.765e-17 | 1.275127449446e-9 | 3.831e-17 |
| Edge hole | 7.831313977641e-10 | 1.767e-16 | 7.831313977889e-10 | 1.767e-16 |
| Bulk hole | 1.275127450465e-9 | 3.860e-17 | 1.275127451288e-9 | 3.942e-17 |
| Edge site | 1.566262798364e-9 | 3.535e-16 | 1.566262799042e-9 | 3.542e-16 |
| Bulk site | 2.550254899252e-9 | 7.625e-17 | 2.550254900735e-9 | 7.773e-17 |

Worst row/site errors are 1.768e-16 / 3.535e-16 at 4097 and 1.775e-16 /
3.542e-16 at 6144. Maximum per-row grid difference is 8.237e-19, again below
1e-10. The original empty-window and exact leakage gates remain green.

**Preservation and reproducibility.** The existing construction, PHS,
resolution, low-order moment, ED-physics, high-order window, edge/bulk,
leakage, and entry-contract values reproduce unchanged at printed precision.
The topological edge-electron recurrence remains bitwise reproducible. The
spectral quadrature consumes only the FP64 LDOS grid; its long-double
accumulators do not alter KPM production moments or the analytic W gate.

**Budget and suite result.** The executed work stays within the predeclared
budget of 167788544 LDOS recurrence evaluations plus the same order of
long-double transform products. Only one grid is stored at a time: the
6144-point grid occupies 98304 bytes = 96 KiB (the protocol's approximate
"98 KiB" used decimal-kB sizing). No actual memory high-water mark was
measured. Focused R5 passes. The first green full standard CTest passes 6/6
in 23.75 s: stub 0.00 s, R1 0.00 s, R2 0.05 s, R3 5.09 s, R4 16.68 s, and
R5 1.93 s. After the final comment/documentation update, the delivered tree
rebuilt and full CTest again passed 6/6 in 23.64 s, with R2 0.05 s,
R3 5.01 s, R4 16.65 s, and R5 1.92 s. These are correctness-test elapsed
times, not performance results. R5 is green with primary/final grid 4097,
independent confirmation at 6144, and no open disposition.
