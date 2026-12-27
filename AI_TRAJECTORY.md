# AI Derivation and Verification Summary (PC-90952)

## Models and Environment
- **AI models and settings**: GPT-6 series.
- **Computational verification**: Python (`python-flint` ball arithmetic, `mpmath` 60-digit quadrature) and C++17 (`clang++ -std=c++17 -O3 -ffp-model=strict`).

## Workflow and Audit Scope
1. **Derivation (`PROOF.md`, `TAILS.md`, `LARGE.md`, `CERTIFICATE.md`, `RIGIDITY.md`)**: Constructed the periodic reference survival profile at the stationary logarithmic spacing $h^*$, derived the exact potential telescoping inequality over arbitrary correlated randomized schedules, proved analytic tail bounds for $c < -3$ and $c \ge 12$, certified the remaining finite window $c \in [-3, 12]$ by ball arithmetic, and proved asymptotic rigidity of minimizing schedules.
2. **Independent Analytic Review (`audit/ANALYTIC_REVIEW.md`)**: Checked `PROOF.md`, `TAILS.md`, `LARGE.md`, and the analytic interfaces of `CERTIFICATE.md`, `scripts/tables.py`, and `scripts/finite.cpp` without rerunning the C++ verifier.
3. **Independent Phase & Rigidity Review (`audit/PHASE_REVIEW.md`)**: Checked `PROOF.md`, `TAILS.md`, `LARGE.md`, and `RIGIDITY.md`, and wrote/ran the independent 60-digit `mpmath` check `scripts/phase_check.py`.
4. **Independent Interval Certificate Reproduction (`audit/INTERVAL_REVIEW.md`)**: Independently regenerated the `python-flint` tables (`table.txt` SHA-256 `74020445715e62d61f90f3d5c1a97494145158e42dfe7779438e3e1fcbd5c396`) and executed both strict and double-padded C++17 builds of `scripts/finite.cpp`; this review did not cover `RIGIDITY.md`.
5. **Final End-to-End Execution**: Prior to packaging, `scripts/tables.py | finite` (with `-ffp-model=strict`) and `scripts/phase_check.py` were executed end-to-end and passed all assertions (`ripple derivative bound 4.7150286e-06`, `short margin 0.52430459`, `central margin 0.018263584`, intermediate block margins `>= 1.3087315e-05`, and all five periodic perturbations strictly increasing the cost).

## Trace
`trace/session_trace.jsonl` preserves a chronological, sanitized record of the key mathematical derivation, check, and verification steps for PC-90952.
