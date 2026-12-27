# Tail estimates for the integral in (1)

Use the notation in PROOF. All absolute estimates of integrated errors below also hold with the weight \(e^{\epsilon v}\), \(0\le\epsilon\le.001\). Write \(f=d(u),\ H=H(v),\ Q=P(u)\), and put
\[
 B=A(w)+sC(u)-C(v),\qquad E=T(w)H-H(u).
\]
Expansion around the trial value \(\sqrt p=H\) gives
\[
 F=P(v) A(w)+(sP(v)-Q)C(u)-f E^2
 -\frac{(H B-f T(w)E)^2}{b},\qquad b=B+d(v)-fs. \tag{4}
\]
At \(c=0\), both \(B\) and \(E\) vanish.

## 1. The left tail

Write \(x=\max(v,w)\le-7\), \(m=\min(1,\ell)\). Then \(x-.5\le u\le x+.48\), \(m\ge.47\min(1,r)\), and \(f\le2e^{-x/5}\). For \(t\le-6.5\), each of
\[
 S(t)-1,\quad T(t)-1,\quad A(t)-e^t,\quad P(t)-1,\quad H(t)-1
\]
and its first two derivatives is bounded in absolute value by \(10^{-38}e^{4t}\). For details put \(q=e^{-t}/4\ge166\). The erfc bound, \(S'=-\sqrt{q/\pi}e^{-q}\) and \(S''=(q-1/2)S'\) give a bound \(10^{-43}e^{4t}\) for the first function and derivatives, since \(10^3 q^6 e^{-q}<10^{-43}\) there. Integrate \(A'=e^tS\) for the third. Sum the corresponding log bounds for the product with ratio \(e^{-4h}\), and use the chain rule for the square roots.

Define the periodic function
\[
 J(t)=\sum_{j\in\mathbb Z}P(t+jh)A(t+jh)
 =P(t)C(t)+\sum_{k\ge1}P(t-kh)A(t-kh).
\]
The series and its first derivative converge locally uniformly by the preceding estimates and §2. For \(t\le-6.5\) the last sum equals \(e^t/a\) up to \(10^{-36}e^{4t}\), including its derivative. In particular \(|J|\le11\). The interval check on \([-8,-7]\) in CERTIFICATE gives
\(|C'(t)+e^t/a|<10^{-5}\). This covers a period. Therefore \(\sup|J'|<1.1\cdot10^{-5}\), and for \(t\le-6.5\)
\[
 C(t)=J(t)-e^t/a+R(t),\qquad
 |R(t)|+|R'(t)|\le10^{-34}e^{4t}.
\]
In \(B\) the exponential terms cancel because \(e^w=(e^u-e^v)/a\). By periodicity,
\(|J(u)-J(v)|\le1.1\cdot10^{-5}m\).
For \(\ell<1\) estimate differences of the remainders and of \(H\) by their first derivatives times \(\ell\). For \(\ell\ge1\) use their endpoint bounds. Since \(e^{4w}\le e^{4x}\min(1,r)\), it follows that
\[
 |B|\le2\cdot10^{-5}m,\qquad
 |E|+|sP(v)-Q|\le10^{-33} e^{4x}m.
\]
Over \([v,u]\), \(-d'(t)\ge.28 e^{-t/5}\). Integrating over just its first length \(m\) gives \(b\ge.2 e^{-v/5}m\). Now (4) implies
\[
 |F-e^w|\le 3\cdot10^{-9} m e^{v/5}+10^{-30}m e^{3x}. \tag{5}
\]
Its integral to any endpoint in the left tail is below \(10^{-7}\min(1,r)\), since \(m\le\min(1,r)\) and \(dx=dv\).

For \(|c|\le1/64,\ v\le-8\), we also have
\[
 F(v,c)-F(v,0)-c F_c(v,0)
 \ge -c^2(2\cdot10^{-8}e^{v/5}+10^{-27}e^{3v}). \tag{6}
\]
Indeed \(\ell'\in(0,1)\), \(0<\ell''\le1/4\), \(m>.45\), and the expansion of \(B\) gives \(|B_c|\le2\cdot10^{-5}\). Also \(|E_c|\le10^{-33}e^{4v}\). Bound the two squares in (4) by using their zeros at zero. For the first two terms in (4), \(A''(w)=e^w(S+S')\ge0\), while \(sP-Q\) has first and second derivatives bounded by \(10^{-32}e^{4v}\). Use \(sP-Q=0\) at zero and \(|C'|\le1\) on this left range to obtain (6). The same reasoning bounds the absolute linearization error by the displayed error plus \(2c^2e^v\). The linear coefficient is integrable.

## 2. The right tail

For \(v\ge 8\), the first sixteen factors give
\[
 P(v)\le.57^{16} e^{-8v+68h}\le10^{-17}e^{-8(v-8)}. \tag{7}
\]
We list derivative bounds used below. For \(t\ge8\),
\[
 |P'|\le 3(1+t)P,\quad |P''|\le20(1+t)^2P,\quad
 |C'|\le 2e^{t/2},\qquad |C''|\le 4 e^{t/2}.
\]
Indeed with \(q=e^{-z}/4\), the ratio \(|S'(z)|/S(z)\) is at most \(1/2\) by the integral for erf. For \(q\le1\), \(|S''|/S\le1/2\) as well. When \(q\ge1\), both ratios are at most \(2/q\), from \(S\ge.8\) and the explicit derivatives in §1. There are at most \((t+\log 4)/h\) factors of the first kind, and the sums for the latter are bounded by \(2/(1-e^{-h})\). Apply the product rule. For \(C\) differentiate the finite recursions, use \(C(t)\le5e^{t/2}\), \(|A'|,|A''|\le.57 e^{t/2}\), and \(S(t)e^{h/2}<.014\). These estimates pass to the series by local uniform convergence, also immediate from the product bound on successive nonnegative arguments.

Since \(A\le 2e^{v/2}/\sqrt\pi\), one more recursion gives
\[
.25e^{v/2}\le X(v)\le d(v)\le 1.6e^{v/2},\qquad
 |X'(v)|\le3e^{v/2}.
\]
In particular \(|X(u)-X(v)|\le 6e^{v/2}(e^{\ell/2}-1)\le 3ar e^{v/2}\).
Also \(A(w)\ge s r e^v\). Thus
\[
 b\ge (1-s)X(v)+ A(w)/2. \tag{8}
\]
Both \(Y,Z\) decrease here. To see this, for each of the first 12 factors \(q\le e^{-8+12h}/4<.03\), so \(-S'/S\ge e^{-q}/2>.48\). This dominates the positive logarithmic derivatives of \(d\) and \(d+C\), which are at most.5 and 2 respectively. Furthermore
\[
 |Y(u)-Y(v)|\le 6(1+v)\min(1,\ell)e^{v/2}H(v)
\]
by the bounds on \(P'\) and \(d'\), using monotonicity of \(Y\) and a derivative bound on \([v,v+1]\) if \(\ell<1\). Splitting
\(n=(1-T)Y(v)+T(Y(v)-Y(u))\) and using (8) gives
\[
 0\le n^2/b\le
 21(1-s)e^{v/2}P(v)+144(1+v)^2\min(1,\ell)^2 P(v)/r.
\]
Since \(1-s\le\min(1,re^v)\), the negative part of \(F\) has weighted integral below \(10^{-7}\min(1,r)\) by (7). For the absolute majorant in (2), add \(Z(v)-Z(u)\), bounded for \(\ell<1\) by \(100\ell(1+v)e^{v/2}P(v)\) using the derivative bounds, and otherwise by \(Z(v)\).

Finally for \(|c|\le1/64\), equation (4) gives
\[
 |F(v,c)-F(v,0)-c F_c(v,0)|
 \le 10^5 (1+v)^2 e^{v/2} P(v)c^2. \tag{9}
\]
Here \(s<.02\), \(u<v+1\), \(b\ge.2e^{v/2}\).
Use \(|B_c|\le 10e^{v/2}\), \(|E_c|\le 5(1+v)H(v)\), and the zeros at zero. For the first two terms, the first and second derivatives of \(sP(v)-Q\) are bounded by \(100(1+v)^2 P(v)\), so two differentiations suffice. These same estimates give an integrable linear term. By (7), (9) and (6), the combined integrated linearization error from the two tails is bounded below by \(-10^{-4}c^2\), as required.
