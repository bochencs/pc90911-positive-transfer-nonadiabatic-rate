# PC-90911 — Positive Imaginary-Time Transfer and Local Estimation of a Golden-Rule Rate

Solution to OpenPhysics Commons problem **PC-90911** (*Nonadiabatic ring-polymer molecular dynamics and branch-point singularity criteria in the Marcus inverted regime*, `#7898`).

## Main Result

We construct a sign-problem-free open imaginary-time transfer estimator of the full positive two-energy spectral measure $\nu(dw)$ paired with a strictly convex local Gaussian-windowed estimator
$$\frac{1}{\hbar^2} \min_{c \in \mathbb{R}} J(c), \qquad J(c) = \frac{\sqrt{2\pi}}{\eta} \int \exp\!\left[-\frac{w^2}{2\eta^2} - cw + \frac{r^4 c^2}{2\eta^2}\right] \nu(dw),$$
which requires no analytic continuation of the free energy, no negative-time propagation, and no prior saddle or branch-point location.

- **Exact high-temperature classical limit & spectator invariance**: Fixed nominal bead spacing $P = \lceil \beta\hbar/t_* \rceil$ reduces to diagonal single-bead weights yielding the exact coarea formula as $\beta \to 0$; uncoupled spectator blocks factor out identically (verified analytically and across $100 \times 1{,}000$ quartic-spectator draws with $0.0$ relative shift).
- **Unified semiclassical limits (stationary & branch-point)**: Under explicit local analyticity and quantitative error bounds (§3), the estimator asymptotically reproduces both the stationary-action instanton rate and the branch-point instanton rate (verified analytically on the unequal-frequency harmonic model for $\omega_{\rm P} \in \{1, 1.5, 2, 3, 4\}$).
- **Four reproducible numerical benchmarks** (`scripts/benchmark.py`, `scripts/sensitivity.py`, Python 3 + NumPy + SciPy):
  1. **Predissociation (1D anharmonic wall)**: ratios $0.99712\text{--}1.01112$ (driving force, 501 points) and $1.00012\text{--}1.05383$ (inverse temperature, 221 points) vs. Lobatto/Numerov scattering references.
  2. **Exponentially damped Ohmic bath**: ratios $0.99596\text{--}1.00601$ (16 modes) and $0.99993\text{--}1.00085$ (64 modes) across 1,001 driving forces, with max 16-to-64 relative drift $0.54467\%$ (explicitly documenting sensitivity to the line-resolution rule vs. $1.30374\%$ unbroadened short-time drift).
  3. **Unequal-frequency harmonic model**: ratios $1.01629, 1.01550, 1.01208, 1.00302, 1.00108$ at $s=1$ and convergence to the stationary ($p=1, 1.5$) and branch-point ($p=2, 3, 4$) instanton asymptotics at $s=8$.
  4. **Spectators & coupled 2D anharmonic bath**: exact zero shift with 1,000 quartic spectators; randomized shifted-midpoint transfer converges to $1.769458$ (within $0.067\%$ of Galerkin reference $1.770629$) at $\eta = 0.35$.
- **Explicit scope boundaries**: No polynomial-time complexity claim in coupled dimensionality; general anharmonic semiclassical asymptotics rely on the local correlation error bounds in §3; finite bound-system comparisons use explicit finite line resolutions; optional Debye and arbitrary electronic coupling extensions are outside the reported checks.

## Repository Contents

- `PROOF.md`: Complete analytical derivation and numerical validation report.
- `paper.tex`, `paper.pdf`, `paper/main.pdf`: Typeset manuscript.
- `scripts/`: Complete reproducible Python/NumPy/SciPy implementation (`positive.py`, `wall.py`, `wall_eval.py`, `lobatto.py`, `scattering.py`, `compound.py`, `drift.py`, `branch.py`, `bath.py`, `benchmark.py`, `sensitivity.py`).
- `check_output.txt`, `sensitivity_output.txt`: Live verification outputs of `scripts/benchmark.py` and `scripts/sensitivity.py`.
- `trace/session_trace.jsonl` and `AI_TRAJECTORY.md`: Desensitized AI research trajectory and summary.
- `CITATION.cff`, `SHA256SUMS`: Citation metadata and SHA-256 checksums.

## Verification

```bash
cd scripts
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B benchmark.py
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B sensitivity.py
cd ..
shasum -a 256 -c SHA256SUMS
```
