# PC-90952. Optimality of a single random geometric phase

**No admissible schedule can beat the optimal random geometric phase.** The two infima coincide and a single geometric law attains them. The optimal value is in
\(1.7889124829163964\pm 10^{-14}\).
This proof uses an explicit interval calculation. Its finite checks are in `scripts/tables.py` and `scripts/finite.cpp`, with their error analysis in `CERTIFICATE.md`. The analytic estimates are in `TAILS.md` and `LARGE.md`.

## 1. A reference schedule

Write \(y=x^2\). A free attempt of length \(ye^v\) has survival probability \(S(v)\) and mean elapsed time \(y A(v)\) including stops inside the attempt. By reflection and integration,
\[
 S(v)=\operatorname{erf}(e^{-v/2}/2),\qquad
 A(v)=\int_{-\infty}^v e^zS(z)\,dz
 =e^v S(v)+\frac{e^{v/2}}{\sqrt\pi}e^{-e^{-v}/4}
 -\frac{1-S(v)}2.
\]
For a step \(h\) close to 0.47525, define
\[
 P_h(v)=\prod_{k\ge1} S(v-kh),\qquad
 C_h(v)=\sum_{j\ge0}A(v+jh)\prod_{k=0}^{j-1}S(v+kh),
 \qquad g(h)=\frac1h\int_{\mathbb R} P_h(v)A(v)\,dv.
\]
We use the identities \(P_h(v+h)=P_h(v)S(v)\) and
\(C_h(v)=A(v)+S(v)C_h(v+h)\).
The real bounds \(1-S(v)\le e^v\), \(S(v)\le.57e^{-v/2}\) and
\(A(v)\le\min(e^v,1.2e^{v/2})\) give convergence. In particular \(P_h\) decays faster than any exponential at the right, and \(C_h(v)\le 10(1+e^{v/2})\). See LARGE §1 for elementary details.

For a geometric schedule starting at phase \(U\), the total expected normalized cost conditional on \(U\) is \(C_h(hU-\log y)\). For \(a=-\log y\),
\[
 \frac1h\int_a^{a+h} P_h(v)C_h(v)\,dv
 =\frac1h\int_a^\infty P_h(v) A(v)\,dv.
\]
As \(a\to-\infty\), the factor \(P_h\) on the left converges uniformly to 1 and \(C_h\) is bounded there. Thus one shared phase gives limit \(g(h)\).

Fix a stationary point \(g'(h)=0\) in
\(0.4752505127759957702332\pm 2\cdot10^{-21}\)
as certified in CERTIFICATE §1. Put \(a=e^h-1\), \(g=g(h)\) and suppress the step subscript. We will prove the lower bound \(g\) for every admissible schedule. This also proves optimality among all steps, without assuming a shape for the cost curve.

## 2. A potential depending on the entire survival profile

For a fixed deterministic schedule, place fictitious attempts of durations \(e^{-kh}\), \(k\ge1\), before the first real one. Use them only to multiply all actual costs by \(P(-\log y)\). Before trial \(i\), write
\[
 z_i=\log\big(1+a\sum_{j<i}t_j\big),\qquad
 v=z_i-\log y,\qquad
 p=P(-\log y)\prod_{j<i} S(\log(t_j/y)).
\]
Then \(1-p\le e^v/a\le2e^v\) by the union bound. For the next trial set
\[
 c=\log t_i-z_i,\qquad
 r=e^c,\qquad \ell=\log(1+ar),\qquad
 u=v+\ell,\quad w=v+c,\quad s=S(w).
\]
The updated variables are \(z_{i+1}=z_i+\ell\), \(u\), \(sp\). Define
\[
 d(v)=\tfrac32(e^{-v/5}+e^{v/2}),\quad
 H=\sqrt P,\qquad
 V_v(p)=(p-P(v)) C(v)-d(v)(\sqrt p-H(v))^2.
\]
The normalized trial cost plus the change of potential is
\[
 \Delta=p A(w)+V_u(sp)-V_v(p).
\]
Put \(X=d-C,\ Y=dH,\ Z=(d+C)P,\ T=\sqrt S\). Then
\[
 b=A(w)+X(v)-s X(u),\qquad n=Y(v)-T(w)Y(u),\qquad
 \Delta=Z(v)-Z(u)-2n\sqrt p+b p.
\]
Whenever \(b>0\), this gives the history-independent lower bound
\[
 \Delta\ge F(v,c):=Z(v)-Z(u)-n^2/b. \tag{1}
\]
For \(c=0\), one has \(u=v+h\), \(b=d(v)-s d(u)\), \(n=bH(v)\), and
\(F(v,0)=P(v)A(v)\).

## 3. Checking the integral inequality

For all \(c\le12\) the estimates in TAILS and CERTIFICATE show \(b>0\). Write
\[
 I(c)=\int_{\mathbb R}F(v,c)\,dv-\ell g.
\]
First, \(I(0)=0\) and \(I'(0)=0\). To see the derivative identity, choose \(p_c(v)=P_\ell(v+c)\) in (1), so \(sp_c(v)=p_c(v+\ell)\). The potential at \(p_c\) is integrable on both ends by the bounds of §1. Its integral is invariant under translation. Thus \(I(c)\le \ell[g(\ell)-g(h)]\) for \(c\) close to zero, with equality at zero. The right side has zero derivative. Differentiability of the left side follows from the integrable linearization in TAILS. This proves the identity.

We give the bounds from the finite checks and explain how the tails enter.

* On \(|c|\le 1/64\), the second derivative of \(\int_{-8}^8F(v,c)\,dv-\ell g\), divided by two, exceeds 0.018. The two discarded tails contribute at least \(-10^{-4} c^2\) after their constant and linear terms are removed. Hence \(I(c)\ge.017 c^2\).
* On \([-3,-1/64]\cup[1/64,12]\), split the parameter into the intervals used by `scripts/finite.cpp`. For each interval with right endpoint \(c_1\) put \(L=-7-\lceil\max(c_1,0)\rceil\). The check gives
\[
 \int_L^8 F(v,c)\,dv+e^{L+c}-\ell g >1.29\cdot10^{-5}.
\]
The left tail differs from \(e^{L+c}\) by less than \(10^{-7}\), and the right tail has negative part below \(10^{-7}\).
* For \(c\le-3\), the check gives \(\int_{-7}^8F(v,c)\,dv-\ell g>.52 r\). The tails together cost at most \(2\cdot10^{-7}r\).

Consequently \(I(c)\ge0\) for all \(c\le12\). Also
\[
 \sup_{c\le12}\frac1\ell
 \int |e^{\epsilon v}-1|\, |F(v,c)|\,dv\longrightarrow0
 \qquad(\epsilon\downarrow0). \tag{2}
\]
Indeed the tail estimates supply an integrable majorant after division by \(\ell\), even after multiplication by \(1+e^{.001v}\). On bounded sets use continuity away from \(r=0\), and the divided differences in CERTIFICATE §4 near \(r=0\).

For \(c>12\), apply LARGE (1) on \([-7-c,8]\) using \(1-p\le2e^v\). This gives the lower bound \(2(1-e^{-\epsilon\ell})/\epsilon+.01\) for the weighted integral of \(\Delta\) there. The same two tail bounds on \(F\) cost less than \(.001\), uniformly in \(c\) and \(0<\epsilon\le.001\). This step only uses (1) on the tails.

Combining both ranges, there exists \(\eta_\epsilon\to0\), independent of the schedule, such that
\[
 \int_{\mathbb R}e^{\epsilon v}\Delta\,dv
 \ge (g-\eta_\epsilon)\frac{1-e^{-\epsilon\ell}}{\epsilon}.
 \tag{3}
\]
Here \((1-e^{-\epsilon\ell})/\epsilon\le\ell\), and \(g<2\).

## 4. Passing to arbitrary randomization

For each deterministic realization multiply (3) by \(e^{-\epsilon z_i}\). The integration measure becomes \(y^{-\epsilon}d\log y\), with reversed orientation. Summing up to the first \(N\) real attempts telescopes on both sides. The initial potential vanishes. For each finite prefix all integrals exist. At large \(y\), \(1-p\le 2e^v\) gives integrability of the potential. At small \(y\), both \(p\) and \(P(v)\) decay faster than any power by the fictitious past.

Let \(M(y)\) be the unmodified Brownian mean for that realization. It suffices to consider randomized laws for which \(R=\limsup_{y\to\infty}\mathbb E M(y)/y<\infty\). Then
\[
 J_\epsilon=\int_0^\infty y^{-\epsilon} P(-\log y)
 \frac{\mathbb E M(y)}y\,d\log y<\infty,
 \qquad \limsup_{\epsilon\downarrow0}\epsilon J_\epsilon\le R.
\]
For the small end use monotonicity of \(M(y)\) by coupling the same paths. For the large end use the defining upper bound for a limsup. Tonelli gives integrability for almost every realization at each fixed \(\epsilon\).

Only the positive part of the terminal potential needs control. With \(p=p_N\), \(z=z_N\), and \(P_0=P(-\log y)\), failure throughout the real prefix gives
\[
 p\le P_0,\qquad p(e^z-1)\le a P_0 M(y).
\]
Thus \(V_v(p)^+\le p C(v)\) tends to zero for almost every \(y\), since \(z\to\infty\). \(\sqrt{1+t}\le1+\sqrt t\) gives an integrable bound \(10P_0(1+y^{-1/2}+\sqrt{a M(y)/y})\). This suffices for dominated convergence. The sum of the normalized costs increases to \(P_0 M(y)/y\) by independence and the elapsed-time formula, including the possibility of infinite elapsed time. Therefore (3) gives \(J_\epsilon\ge(g-\eta_\epsilon)/\epsilon\) after passage to the limit and expectation. Sending \(\epsilon\downarrow0\) proves \(R\ge g\). This argument averages over fixed targets with a common weight and never chooses a target from the random seed.

Together with §1 this proves \(\rho=G=g\).
