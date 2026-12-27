# Exact Optimality and Rigidity of a Single Random Geometric Resetting Phase for Brownian Search (PC-90952)

## Overview

This repository provides a complete, self-contained, computer-assisted proof settling [PC-90952](https://openrsi.foundation/openrsi-physics/commons/p/PC-090952/): for one-dimensional Brownian motion searching for a target at unknown distance $y > 0$ under admissible randomized (including arbitrarily correlated) resetting schedules chosen independently of the target, the minimax competitive ratio $\rho$ equals the optimal single random geometric-phase cost $G$:

$$\rho = G = 1.7889124829163964300 \pm 3.15 \times 10^{-20},$$

achieved at the unique stationary logarithmic spacing

$$h^* = 0.47525051277599577023 \pm 4.21 \times 10^{-21}.$$

Prior submissions [#8525](https://github.com/OpenRSI-Foundation/physics-commons/issues/8525) (proposal, lower bound $1.6299$, upper bound $1.78891249$), [#9146](https://github.com/OpenRSI-Foundation/physics-commons/issues/9146) (lower bound $1.636$), and [#9389](https://github.com/OpenRSI-Foundation/physics-commons/issues/9389) (lower bound $1.788912$, gap $0 \le G - \rho < 4.9 \times 10^{-7}$) left exact equality $G = \rho$ open. We close the remaining gap completely via a global potential-telescoping inequality with a rigorous interval-arithmetic certificate on finite step shifts $c \in [-3, 12]$ and explicit analytic tail bounds for $c < -3$ and $c > 12$, and further establish quantitative asymptotic rigidity of near-optimal schedules.

## Repository Layout

- `paper.pdf` (and `paper/main.pdf`, `paper/main.tex`): Compiled standalone manuscript uniting all proof modules and independent audit records.
- `PROOF.md`: Main proof of $\rho = G$ via the periodic reference survival profile, potential functional, and weighted telescoping over correlated schedules.
- `TAILS.md`: Explicit analytic tail bounds for left ($v \le -8$), right ($v \ge 8$), and short-step ($c < -3$) regimes.
- `LARGE.md`: Analytic lower bound covering large step shifts $c \ge 12$ uniformly in the survival ratio.
- `CERTIFICATE.md`: Specification of the rigorous interval-arithmetic verification bridging $-3 \le c \le 12$ and the quadratic central margin on $|c| \le 1/64$.
- `RIGIDITY.md`: Quantitative asymptotic rigidity of minimizing schedules (log-step concentration and pointwise convergence $m(x) \to G$).
- `scripts/tables.py`: Rigorous `python-flint` ball-arithmetic generator for the stationary spacing $h^*$, value $G$, and Taylor tables (`table.txt` SHA-256 `74020445715e62d61f90f3d5c1a97494145158e42dfe7779438e3e1fcbd5c396`).
- `scripts/finite.cpp`: C++17 strict-floating-point ball-arithmetic verifier for the ripple bound, short-step margin, central curvature, and all intermediate blocks $c \in [-3, 12]$.
- `scripts/phase_check.py`: Independent 60-digit `mpmath` phase-integration and periodic-perturbation check.
- `audit/ANALYTIC_REVIEW.md`: Independent review of `PROOF.md`, `TAILS.md`, `LARGE.md`, and analytic interfaces of `CERTIFICATE.md` and `scripts/{tables.py,finite.cpp}`.
- `audit/PHASE_REVIEW.md`: Independent review of `PROOF.md`, `TAILS.md`, `LARGE.md`, and `RIGIDITY.md`, paired with `scripts/phase_check.py`.
- `audit/INTERVAL_REVIEW.md`: Independent regeneration and strict/padded C++17 verification of `scripts/tables.py` and `scripts/finite.cpp` (scope excludes `RIGIDITY.md`).
- `trace/session_trace.jsonl` and `AI_TRAJECTORY.md`: Sanitized derivation trace and methodology summary.
- `CITATION.cff` and `SHA256SUMS`: Citation metadata and file integrity checksums.

## Reproduction

```bash
clang++ -std=c++17 -O3 -ffp-model=strict scripts/finite.cpp -o /tmp/pc90952_finite
python3 -B scripts/tables.py | /tmp/pc90952_finite
python3 -B scripts/phase_check.py
```

Requires `python-flint` for `scripts/tables.py` and `mpmath` for `scripts/phase_check.py`.
