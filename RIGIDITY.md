# Rigidity on every moving logarithmic window

This is a separate consequence of the strict estimates for PC-90952. For every admissible law with optimal limsup, the normalized mean has limit \(g\). Moreover the steps are asymptotically geometric on each moving window, in the following precise sense. Use \(z_i,c_i,\ell_i\) from PROOF §2, and put
\[
 Q(c)=
 \begin{cases}
 \ell\min(c^2,1),&c\le12,\\
 e^{c/2},&c>12.
 \end{cases}
\]
For any fixed \(A>0\),
\[
 \lim_{s\to\infty}
 \mathbb E\sum_{|z_i-s|\le A} Q(c_i)=0. \tag{1}
\]
Here \(\ell_i=z_{i+1}-z_i\), so very short trials contribute in proportion to the logarithmic lengths they occupy. Formula (1) also rules out a second optimal geometric step.

## 1. A translated weight

Put \(K(v)=P(v)A(v)\), \(\int K=hg\). Choose the constant
\[
 t=-\frac{1}{hg}\int v K(v)\,dv-h/2.
\]
Let \(f(x)=\operatorname{sech}((x-s)/L)\), where \(L\) is sufficiently large. We have \(|f'|\le f/L, |f''|\le f/L^2\) and \(f(z+x)/f(z)\le e^{|x|/L}\). There exist constants \(k>0,C<\infty\), independent of the schedule, \(s,L\), for which
\[
 \int f(z-v)\Delta(v)\,dv
 \ \ge\ (g-C/L^2)\int_0^\ell f(z+t+x)\,dx
 +k f(z) Q(c). \tag{2}
\]
Here \(z=z_i,\ c=c_i\), and the history is arbitrary.

For \(c\le12\) use \(\Delta\ge F\). From TAILS and the divided differences in CERTIFICATE,
\[
 \sup_{c\le12}\ell^{-1}\int(1+v^2)e^{.001|v|}|F(v,c)|\,dv<\infty.
\]
This follows on the left from (5) and the bound \(r/\ell=O(1)\) in this range, and on the right from (7)–(8). The difference between the integral of \(F\) with weight and \(g\int_0^\ell f(z+t+x)dx\) is therefore
\[
 f(z) I(c)+ f'(z)J(c) + O(\ell f(z)/L^2),\qquad
 J(c)=-\int v F(v,c)\,dv-g(\ell t+\ell^2/2).
\]
Our translation enforces \(J(0)=0\). The integrable linearization of TAILS, valid also with factor \(|v|\), gives \(J(c)=O(|c|)\) near zero. Elsewhere \(J(c)=O(\ell)\). Hence \(|J|\le C_1\sqrt{\ell Q(c)}\). The strict estimates of PROOF §3 give \(I(c)\ge k_1 Q(c)\) for a fixed \(k_1>0\) throughout this range. Complete the square using \(|f'|\le f/L\), and use that \(\ell f(z)\) is comparable with the translated integral for bounded \(\ell\). This proves (2).

For \(c>12\) repeat LARGE §2. After division by \(f(z)\), the contribution on \([-7-c,8]\) is at least
\[
.86e^{c/2}-4-e^{(c+8)/L}\big(20+113+6(c+8)\big).
\]
Indeed the positive term uses only \([-8,-1]\), where the weight ratio is at least \(e^{-8/L}\). By (5), the left-tail negative error after weighting is at most \(10^{-6}e^{(c+8)/L}\), and §2 of TAILS bounds the right-tail negative error by \(10^{-6}\). The translated integral divided by \(f(z)\) is at most \(c e^{(|t|+c)/L}\). These bounds prove (2) uniformly for sufficiently large \(L\). To see uniformity, divide by \(e^{c/2}\). The negative terms after division are bounded by constants times polynomials of degree one times \(e^{-(1/2-1/L)c}\), each decreasing on \([12,\infty)\). At 12 the remaining margin is strictly positive for \(L=\infty\).

## 2. Weighted lower bound and rigidity

Use the same fictitious past as in PROOF. The terminal bound there applies with \(f(\log y)\,d\log y\) in place of \(y^{-\epsilon}d\log y\), since this weight is integrable at the right and bounded on the left. Sum (2), use dominated convergence for the upper bound on the terminal potential, and take expectation. Writing
\[
 m(x)=e^{-x}\mathbb E T(e^{x/2}),\qquad
 m_0(x)=P(-x)m(x),
\]
gives
\[
 \int_{\mathbb R} f(x)m_0(x)\,dx\ge
 (g-C/L^2)\int_t^\infty f(x)\,dx+
 k\mathbb E\sum_i f(z_i)Q(c_i). \tag{3}
\]
For any fixed \(L\), the integral of \(f(m_0-g)_+\) tends to zero as \(s\to\infty\). In fact \(m_0\) is bounded globally by monotonicity of the mean on bounded target intervals and fast decay of the fictitious survival factor. Also \(\limsup m_0\le g\). Translate the weight to apply dominated convergence. Since \(\int f=\pi L\), (3) now gives
\[
 \limsup_{s\to\infty}\left[
 \int f(x)(g-m_0(x))_+\,dx
 + k\mathbb E\sum_i f(z_i)Q(c_i)\right]\le C\pi/L.
\]
On \([s-A,s+A]\) the weight is at least \(\operatorname{sech}(A/L)\). Sending \(L\to\infty\) proves (1) and local vanishing of the integrated negative deficit. If \(m(x_n)\le g-\delta\) along a sequence tending to infinity, monotonicity gives \(m_0(x_n-b)\le e^b(g-\delta)\) for all \(b\ge0\). A fixed interval of small positive \(b\) contradicts the deficit conclusion. Thus \(m(x)\to g\).

For a geometric schedule with step \(h'\), \(c_i\to \log((e^{h'}-1)/a)\) uniformly over the starting phase in the question, and \(\ell_i\to h'\). A window of radius \(2h'\) then contradicts (1) unless \(h'=h\).
