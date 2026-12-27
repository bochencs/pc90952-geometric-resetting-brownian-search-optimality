# PC-90952. Independent review of the integral proof

I checked [PROOF](PROOF.md) , [TAILS](TAILS.md), [CERTIFICATE](CERTIFICATE.md)  and [RIGIDITY](RIGIDITY.md) against the listed question. The first sentence of PROOF has since been clarified. The separate large-parameter estimate [LARGE](LARGE.md) is my contribution. Its \(r\) is \(a\) in PROOF, and its corrected integrand is precisely \(\Delta\) there. I found no blocking error.

## 1. Global arguments

Reflection at positive distance \(x\) with variance \(2t\) gives the survival \(\operatorname{erf}(x/(2\sqrt t))\). Integration before the planned reset gives \(A\) with the negative half-erfc term. Multiplying by the fictitious survival scales down every real cost by the same positive function of the target. The total prior duration after adding the fictitious past is \(e^{z_i}/a\). This yields the stated union bound without assuming any order on the real attempts.

With \(H=H(v)\) and \(T=T(w)\), substitution of \(\sqrt p=H+\eta\) into the potential increment gives the coefficients
\[
 1:\ P(v)A(w)+(sP(v)-P(u))C(u)-d(u)(TH-H(u))^2,\qquad
 \eta:\ 2HB-2d(u)T(TH-H(u)),\qquad
 \eta^2:\ b.
\]
This verifies the minimum in TAILS (4), including the sign of its mixed term. The first derivative at \(c=0\) can be checked without differentiating the minimizer. The comparison family \(P_\ell(v+c)\) advances to \(P_\ell(v+\ell+c)\) on failure. The two potential integrals cancel under translation, and the integral of its cost is \(\ell g(\ell)\). At zero there is equality pointwise. The two-sided derivative of the lower envelope thus equals the derivative of this majorant. The integrable linearization bounds justify the derivative.

At fixed finite prefix, terminal failure implies the entire prefix was consumed. Therefore \(p(e^{z_N}-1)\le aP_0 M(y)\). With \(p\le P_0\), this bounds the growing term \(p e^{v/2}\) by \(P_0(y^{-1/2}+\sqrt{aM(y)/y})\). It tends to zero for fixed \(y\) and finite \(M(y)\) as \(z_N\to\infty\). Finite limsup and monotonicity supply finite mean at each positive target. Tonelli and the factor \(P_0\) give an integrable envelope even at small targets. Discarding the negative terminal part has the correct direction. The weighting and telescoping therefore allow arbitrary correlations among times, and the target integration is independent of the realized seed.

## 2. Tails and numerical inequalities

For the actual narrow step bracket \(\log a>-.497\), so \(\max(v,w)-.5<u\le\max(v,w)+.48\). On the left, the periodic identity for \(J\) follows by expanding \(P C\) forward. Differentiating its past term gives \(e^v/a\) up to the stated superexponential bound. Thus \(B\) contains only the small periodic difference and negligible errors. On \([v,u]\), \(-d'\ge.28e^{-t/5}\) in the stated range. After integrating over the first \(m=\min(1,\ell)\), the division by \(b\) in the square costs at most \(5e^{v/5}/m\). In particular the leading squared error is bounded by \(2\cdot10^{-9}m e^{v/5}\). The first derivatives of both squared numerators suffice near zero since their values at zero vanish.

At the right endpoint the 16-factor estimate at \(v=8\) gives less than \(2.17\cdot10^{-18}\). In (8) the shift term is at most \(3ars e^{v/2}\le A(w)/2\), including small \(r\). Bounding the two squared parts of \(n\) separately with twice their squares gives the constants \(2(1.6)^2/.25<21\) and \(4\cdot6^2=144\). The first bound with \(1-s\le\min(1,re^v)\) and the second with \(m^2/r\le\min(r,1)\) allow division by \(\ell\) near zero. The moment bound for the translated weight also follows, since the slowest exponential on the left is \(e^{v/5}\). The right-hand linearization in (9) is integrable with ample margin.

I read `scripts/finite.cpp` and `scripts/tables.py` against the certificate. In the Taylor bound the five geometric sums for orders 0 through 4 are less than \(1.54\cdot10^{-15},5.08\cdot10^{-13},8.17\cdot10^{-11},8.49\cdot10^{-9},6.40\cdot10^{-7}\). The first omitted history argument is below \(-9.47\), and the omitted forward term starts between \(28.2\) and \(50.66\). The half-second-derivative estimate includes the \(e^{L+c}/2\) correction, bounded by.0005. I did not regenerate the full interval tables here. Their reproduction is documented separately in `audit/INTERVAL_REVIEW.md`.

## 3. Translation and rigidity

The translation \(t\) in RIGIDITY makes the linear term \(J(0)\) vanish. The positive quadratic cost near zero and the first-moment bound permit completing the square with a uniform loss \(O(\ell f(z)/L^2)\) for \(c\le12\). For larger \(c\), the growing factor \(e^{(c+8)/L}\) in the negative bound from LARGE loses to \(e^{c/2}\) uniformly, already with positive slack at 12 for large \(L\). The translated interval integrals telescope with lower endpoint \(t\). For each fixed \(L\), the contribution of \(m_0-g\) where positive vanishes by dominated convergence after translation. Sending \(L\) to infinity afterwards gives local integral control. A fixed deficit of \(m\) would persist on a fixed interval immediately to the left by monotonicity of the unnormalized mean. This proves the limit and the stated weighted rigidity without interchanging the two window limits.

## 4. Independent numerical tests

[scripts/phase_check.py](scripts/phase_check.py) integrates the forward recurrence over one random starting phase by Gauss–Legendre quadrature at 60 decimal digits. It treats all earlier fictitious periods as exhausted and adds their integrated time. The offsets are perturbations of each logarithmic gap about \(h_0=0.4752505127759957702332\). This is a numerical diagnostic, separate from the analytic and interval proof.

At \(h_0\pm10^{-21}\), the cost was \(1.78891248291639643002387013952\) to the shown precision. The derivatives were respectively \(-3.16899197671\cdot10^{-21}\) and \(3.15676239781\cdot10^{-21}\). Increasing the order from 16 to 32 changed the cost and derivative by at most \(4.72\cdot10^{-37}\).

| Periodic gap offsets | Excess over reference |
|---|---:|
| \(0.01,-0.01\) | \(4.76604204\cdot10^{-6}\) |
| \(0.2,-0.2\) | \(0.00189895326\) |
| \(0.4,0,-0.4\) | \(0.00607723289\) |
| \(-0.4,0,0.4\) | \(0.00746930290\) |
| \(0.8,-0.4,-0.4\) | \(0.02086361495\) |
