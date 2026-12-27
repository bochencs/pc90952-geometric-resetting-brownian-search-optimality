# Finite verification for PC-90952

Use Python with python-flint, then a C++17 compiler with binary64, round-to-nearest, gradual underflow and assertions enabled.

```
python -B scripts/tables.py > coeffs.tmp
clang++ -std=c++17 -O3 -ffp-contract=off scripts/finite.cpp -o verify.tmp
./verify.tmp < coeffs.tmp
```

The first program uses 144-bit Arb balls and real power series. The second program uses those enclosures for interval differentiation and integration. The checks below specify the numerical tolerances with slack.

## 1. Bracketing a stationary step

Here are analytic error bounds for the infinite sums and products. They also apply to the Taylor tables. Take \(.475<h<.476\), \(z=x+iy\), \(|y|\le.75\), \(q=e^{-z}/4\). From the segment integral for erf,
\[
 |S(z)|\le\min(1.2,.57e^{-x/2}),\qquad
 |A(z)|\le 1.2\min(e^x,e^{x/2}).
\]
For the first constant extend the integral of the absolute value to infinity, giving \((\cos.75)^{-1/2}<1.2\). For the second inequality use \(A'=e^z S\) and integrate horizontally from the left. Integrating the Gaussian horizontally to infinity also gives
\[
 |1-S(z)|\le \frac{\exp(-\Re q)}{\sqrt\pi\Re\sqrt q}.
\]
Consequently any partial product on a step lattice has modulus below 5. Indeed the sum of the last bounds over \(x\le-3\) is less than.04 by geometric comparison, and there are at most seven intermediate factors with \(-3<x<0\). Moreover \(S\) has no zeros in this strip. For \(|q|\ge2\) the tail estimate is below one. For smaller \(|q|\) the integral \(\int_0^1e^{-q s^2}ds\) has positive real part since \(2\sin(.75)<\pi/2\). The positive square roots on the real axis thus extend analytically, as do the corresponding products.

Let \(D_h=\partial_h P_h\). The differentiated series giving \(D_h\) replaces one factor by \(-kS'(z-kh)\). Its modulus is bounded by \(200(4+x_+)^2\), including the other factors. Indeed \(|S'|\le1\) and for \(k>(x+3)/h\), \(|S'(z-kh)|\le.1 e^{-(kh-x-3)}\) by \(S'=-\sqrt{q/\pi}e^{-q}\) at the shifted argument. For \(x\ge13\) we may retain the decay of the first 26 factors. The bound for \(P\) is then \(5(.57)^{26}e^{-13x+175.5h}\). For \(D_h\) multiply \(200(4+x)^2\) by \((.57)^{25}e^{-12.5x+175.5h}\), allowing any one missing factor. These estimates justify differentiation and bound the horizontal integrals of the absolute values of
\[
 f_h(z)=P_h(z)A(z)/h,\qquad
 \partial_h f_h(z)=(D_h(z)-P_h(z)/h)A(z)/h
\]
by \(10^{12}\) apiece throughout the strip.

The full trapezoidal rule of mesh \(1/64\) for each integral has error at most
\(2\cdot10^{12}/(e^{2\pi\cdot64/4}-1)\).
Indeed periodize at this mesh and bound each nonzero Fourier coefficient by shifting its contour a distance \(1/4\) up or down. The exponential decay makes the Fourier series absolutely convergent. Removing the nodes at \(x\ge13\) costs less than \(10^{-30}\) by the 26-factor estimates. At nodes \(x<-7\) replace \(P A\) by \(e^x\) and \(D_h A\) by zero. This costs less than \(10^{-40}\) in the mesh sums by the same Gaussian tails, since \(e^{-x}/4>274\) there and \(q\) grows geometrically. On the remaining mesh the first omitted factor has real argument at most \(13-49h<-10\), so truncating after 48 costs less than \(10^{-40}\) as well. Total error is below \(10^{-29}\).

The interval for \(h\) is the Arb ball constructed in `scripts/tables.py`, centered at \(0.4752505127759957702332\) with requested radius \(10^{-21}\). Outward rounding keeps it inside the stated radius \(2\cdot10^{-21}\). The endpoint computations give \(g'\) between \(-3.18\) and \(-3.16\) times \(10^{-21}\) at the left endpoint, and between \(3.15\) and \(3.17\) times \(10^{-21}\) at the right. Thus there is a stationary step in the ball. Throughout the ball, \(|g-1.7889124829163964|<10^{-14}\), and \(|e^h-1-.608417076047242|<10^{-14}\).

## 2. Taylor enclosures

The eight functions tabulated at all multiples of \(1/16\) from \(-24\) through \(24\) are \(A,S,T,X,Y,Z,\ell,r\). They have modulus below \(10^{14}\) in every closed disc of radius.75 about a tabulation point. To check this, use the strip bounds in §1, \(\Re(1+ae^z)>1\), and \(|C(z)|\le100(1+e^{x/2})\). The last bound follows by summing the negative arguments using \(5\cdot1.2e^x\), then bounding the nonnegative series by \(5e^{x/2}\) as in LARGE §1, times the preceding product bound 5.

In the future recursion in `scripts/tables.py`, the first omitted real argument is at least 26, and less than 52. On the disc the last 24 retained factors each have modulus at most \(.57e^{-(26-.75-24\cdot.48)/2}\). Multiply their product by 5 and the bound on the omitted \(C\). This gives a uniform error below \(10^{-60}\). For the history the first omitted real argument is below \(-9\), by the index formula and \(h>.475\). Even on the disc the omitted product differs from one by less than \(10^{-200}\), by the Gaussian estimate. The square root of this omitted product has the same bound up to a factor two. In particular, truncation affects each of the eight functions by less than \(10^{-50}\) on the disc and hence each Taylor coefficient through degree 32 by less than \(10^{-45}\). The printed binary64 radii include \(10^{-35}\) and dominate this uncertainty. Centers are converted back to Arb before evaluating the radius. The Python decimal outputs round-trip to binary64.

At every evaluation `scripts/finite.cpp` checks that the distance from the tabulation point is below.099. For the Taylor coefficient of order \(j\) about the evaluation argument, the error from terms of degree above 32 is at most
\[
 10^{14}\sum_{k\ge33}(.1/.75)^k \binom{k}{j} (.1)^{-j}.
\]
For \(j=0,1,2,3,4\) these are strictly below \(10^{-14},10^{-12},10^{-10},10^{-8},10^{-6}\), respectively, by the first term and a geometric bound. These amounts are added after Horner evaluation.

For binary64 ball operations, the exact midpoint error in a single elementary operation is bounded by \(2^{-52}\) times the rounded magnitude plus \(10^{-300}\). For a quotient, if \(q\) denotes the exact quotient of the centers, the additional radius is at most \((r_x+|q|r_y)/(|m_y|-r_y)\). Products use \(r_x(|m_y|+r_y)+|m_x|r_y\). The code inflates both the radius calculation and the midpoint contribution with \(2^{-48}\), and adds \(10^{-270}\). This exceeds roundoff in the at most eight operations of any radius calculation. All divisors in use have magnitude above \(10^{-8}\). The cells, midpoints and mesh increments are dyadic. The final printed bounds below are rounded down with slack exceeding final scalar roundoff.

The first independent check applies \(C'=d'-X'\) to every interval of width \(2^{-16}\) in \([-8,-7]\), bounding \(|C'+e^v/a|\) by \(4.72\cdot10^{-6}\).

## 3. The central and intermediate parameters

Jets store derivatives divided by factorials. In \(v\), all shifted arguments have slope one. In \(c\) use the first two coefficients of \(\ell\) for \(u=v+\ell\) and slope one for \(w=v+c\). Every integration cell used to bound the second derivative also verifies positivity of \(b\) throughout the parameter interval.

On \(|c|\le 1/64\), take intervals of width \(1/2048\) and integrate the interval for \(F_{cc}/2\) over \([-8,8]\) by direct enclosure on cells of width \(1/1024\). After subtracting \(g\ell''/2\), the lower bound is 0.01826.

On each intermediate interval \([c_0,c_1]\), use the fixed left endpoint \(L\) of PROOF §3. For each endpoint in \(c\), integrate over \([L,8]\) by composite Simpson with panel length \(1/64\). The error in a panel average is bounded by its length to the fourth power times \(\sup|F_{vvvv}|/2880\), so 0.00834 times the fourth jet coefficient bound suffices as the multiplier of that power. Add \(e^{L+c}-g\ell\). The line between endpoint values is a lower bound for the corrected integral up to a subtraction of
\[
 (c_1-c_0)^2\max(0,\sup I_{\rm corrected}''/2)/4.
\]
To see this, subtract a quadratic with the upper second derivative and use concavity. Compute the upper bound on the half derivative by interval integration in \(v\) with width \(1/128\), adding.0005 for the exponential correction. The parameter steps are at most \(1/16\), reduced near zero as specified in the code. The lower bounds in increasing order of the five blocks are
\[
.03057,\quad.00001308,\quad.00001309,\quad.08861,\quad 2.6651.
\]
The smallest lower bound on \(b\) over all these checks exceeds.0062.

## 4. Arbitrarily short attempts

Divide \(F\) and \(b,n\) in (1) by \(r\), using \(n^2/(rb)=(n/r)^2/(b/r)\). In the differences \([f(v)-f(u)]/r\) for \(X,Y,Z\), use \(-(\ell/r)f'([v,u])\). For example
\[
 b/r=A(w)/r+[(1-s)/r] X(u)- (\ell/r)X'([v,u]).
\]
Here expressions using interval arguments mean enclosures. With \(z=ar\), \(\ell/r=a(1-z/2+z^2/3+\theta)\), where \(|\theta|\le z^3/4<10^{-5}\). The program uses parameter widths \(1/16\) from \(-14\) to \(-3\) and direct integration of the enclosures over \([-7,8]\) on cells of width \(1/128\).

For the remaining range \(0<r\le e^{-14}\), the interval \([0,10^{-6}]\) contains \(r\), and \([0,10^{-6}a]\) contains \(\ell\). Since \(v\le8\), \((1-S(w))/r\le e^{-e^{-8}/(4r)}/r<10^{-30}\), using the true upper endpoint \(e^{-14}\) in the last estimate. This also controls \((1-T(w))/r\). Moreover \(A(w)/r\) is between \(s e^v\) and \(e^v\). These estimates give the final parameter box. Over all boxes \(b/r>.1489\), and the integrated lower bound after subtracting \(g\ell/r\) exceeds 0.5243.
