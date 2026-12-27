# PC-90952. Uniform estimate for long attempts

Let \(0.47\le h\le0.48,\ r=e^h-1,\ c\ge12,\ 0\le\varepsilon\le10^{-3}\). Use \(S(t)=\operatorname{erf}(e^{-t/2}/2)\) and
\[
 A(t)=\int_0^{e^t}\operatorname{erf}(1/(2\sqrt y))\,dy,\quad
 P(t)=\prod_{k\ge1}S(t-kh),\quad
 C(t)=\sum_{k\ge0} A(t+kh)\prod_{j=0}^{k-1} S(t+jh).
\]
Put \(d(t)=\frac32(e^{-t/5}+e^{t/2})\),
\(W_t(p)=pC(t)-d(t)(\sqrt p-\sqrt{P(t)})^2\),
\(\ell=\log(1+r e^c),\ u=v+\ell,\ w=v+c,\ s=S(w)\).
Let \(p=p(v)\in[0,1]\) be measurable with \(p\ge1-2e^v\). Then
\[
 \begin{split}
 D&=p A(w)+W_u(sp)-W_v(p),\\
 \int_{-7-c}^{8}e^{\varepsilon v}
 [D+P(v)C(v)-P(u)C(u)]\,dv
 &> 2\,\frac{1-e^{-\varepsilon\ell}}{\varepsilon}+0.01. \tag{1}
 \end{split}
\]
The quotient at zero means \(\ell\).

## 1. Bounds without truncating the geometric run

For \(x>0\), integration of the Gaussian tail gives
\[
 4x^2\operatorname{erfc}(x)
 \le4x e^{-x^2}/\sqrt\pi\le 4/\sqrt{2\pi e}<1.
\]
Consequently \(1-P(v)\le\sum_{k\ge1}e^{v-kh}=e^v/r\le2e^v\).
The same union bound gives the hypothesis on \(p(v)\) whenever the sum of the previous dimensionless durations is at most \(e^v/r\). This includes a geometric virtual past with duration sum \(1/r\) before scaling by the target.

From the integral formula and \(\operatorname{erf}(x)\le2x/\sqrt\pi\),
\[
 A(t)\le\min(e^t,1.2e^{t/2}),\qquad S(t)\le0.57 e^{-t/2}.
\]
The recursion \(C(t)=A(t)+S(t)C(t+h)\) gives \(C(t)\le5e^{t/2}\) for \(t\ge0\). Use induction on finite sums from the last term, since \(1.2+0.57\cdot1.28\cdot5<5\) and \(e^{h/2}<1.28\), then pass to the increasing limit. For \(t<0\) sum the attempts before the first nonnegative argument using \(A(t)\le e^t\). This gives
\[
 C(t)\le(1-e^{-h})^{-1}+5e^{h/2}<10.
\]
For \(t\ge4\) the integrated formula
\(A(t)=e^t S(t)+e^{t/2}e^{-e^{-t}/4}/\sqrt\pi-(1-S(t))/2\)
and \(\operatorname{erf}(x)\ge2xe^{-x^2}/\sqrt\pi\) imply
\(A(t)\ge e^{t/2}-1/2\).

## 2. Integrated estimate

After discarding two nonnegative terms, the integrand before weighting is bounded below by
\[
 p A(w)+(P(v)-p)C(v)
 -P(u)C(u)-d(u)\max\{s,P(u)\}. \tag{2}
\]
Here \((\sqrt{sp}-\sqrt{P(u)})^2\le\max\{s,P(u)\}\).
For \(v\ge0\), the first two terms together are nonnegative, since \(A(v+c)\ge C(v)\). For \(v<0\), the negative part of \((P(v)-p)C(v)\) is bounded by \(20e^v\). On \([-8,-1]\) use \(p\ge1-2e^v\) and \(w\ge4\) to retain
\[
 \int_{-8}^{-1} e^{\varepsilon v} p A(v+c)\,dv
 \ge e^{c/2-0.008}
 \left[2(e^{-1/2}-e^{-4})-\tfrac43(e^{-3/2}-e^{-12})\right]-\tfrac72
 >0.86 e^{c/2}-4.
\]
For example \(e^{-1/2}>0.606,\ e^{-4}<0.019,\ e^{-3/2}<0.224,\ e^{-0.008}>0.992\) suffice.

Since \(0.59<r<0.62\), we have \(c-1<\ell<c\) and \(-8<u<c+8\). For negative \(u\), the last two costs in (2) integrate without weights to at most
\[
 80+\tfrac32[5(e^{8/5}-1)+2]<113.
\]
For positive \(u\), \(w\ge u\) and
\(s,P(u)\le0.57 e^{h/2}e^{-u/2}\le0.75e^{-u/2}\).
Hence those two costs sum to at most \(0.75(5+3)=6\) at each point. The weight never exceeds \(1.01\). The left hand side of (1) therefore exceeds
\[
 0.86 e^{c/2}-4-1.01(20+113+6(c+8)).
\]
This is greater than \(2c+0.01\) at \(c=12\), using \(e^6>400\). Its derivative stays greater than 2. Finally \((1-e^{-\varepsilon\ell})/\varepsilon\le\ell<c\), proving (1) uniformly.
