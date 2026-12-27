# PC-90952 independent review of the interval certificate

The problem statement for PC-90952 asks for equality of the infimum over arbitrary randomized schedules and the single random geometric phase. The argument covers this question, including correlated schedules, a target fixed independently of the seed, and cost up to the first hit. I found no obstruction in the numerical proof or its analytic application. This review does not address the separate rigidity extension.

Prior submissions #9146 (lower bound 1.636) and #9389 (lower bound 1.788912) both leave the exact equality G = rho open. The conclusion checked here establishes exact equality.

## Reproduction

I regenerated every coefficient with Python 3.12.13 and python-flint 0.9.0, without using a previously produced table. The SHA-256 of the output was `74020445715e62d61f90f3d5c1a97494145158e42dfe7779438e3e1fcbd5c396`. I compiled with `clang++ -std=c++17 -O3 -ffp-model=strict`, with assertions enabled. A second build doubled the binary64 padding from \(2^{-48}\) to \(2^{-47}\) and multiplied every Cauchy allowance by 1.125. Both builds passed.

| Quantity | Strict build | Increased error allowances |
|---|---:|---:|
| Left ripple derivative bound | 0.0000047150286 | 0.0000047150288 |
| Divided short-time bound | 0.52430459 | 0.52430459 |
| Central half-curvature | 0.018263584 | 0.018263583 |
| Smallest intermediate lower bound | 0.000013087315 | 0.000013087309 |
| Smallest intermediate denominator | 0.0062164027 | 0.0062164027 |

These runs reproduce the supplied algorithm and test its tolerance. They share the analytic estimates and the arithmetic implementation. I checked those separately below.

## Infinite products and differentiated quadrature

In the strip of half-width.75, put \(q=e^{-z}/4\). The two bounds for the survival function follow by integrating along the radial segment in the error function. The horizontal ray for the complement gives the stated bound with \(\Re\sqrt q\) in the denominator. For \(|q|\ge2\) this bound is less than one. For \(|q|<2\) the integral after factoring out \(\sqrt q\) has positive real part. This supplies the analytic square roots. The intermediate segment of width 3 contains at most seven lattice factors and \(1.2^7e^{.04}<5\). The same estimate applies to a product missing one factor.

The derivative term in the Python recursion is \(-kS'(v-kh)/S(v-kh)\), including the correct sign and factor from the chain rule. Differentiating the global prefactor contributes \(-1/h\) to the logarithmic derivative. The geometric replacement for nodes strictly left of \(-7\) sums to \(e^{-7}/(e^{1/64}-1)\) before multiplying by the mesh. Its derivative only comes from the global prefactor. The first omitted history argument on the retained mesh is smaller than \(-10\).

Retaining the first 26 factors at the positive end gives the exponent \(-13x+175.5h\). Losing one gives the conservative replacement \(-12.5x+175.5h\). Including the polynomial derivative cost and the growth of \(A\), their mesh tails from 13 are below \(10^{-30}\). The contour shift by 1/4 yields a trapezoid error below \(5\cdot10^{-32}\) even using \(10^{12}\) for the integral norm. These errors are well below the opposite endpoint derivative signs, approximately \(-3.169\cdot10^{-21}\) and \(3.157\cdot10^{-21}\). The full bracket calculation encloses the cost and does not require uniqueness of the root.

## Taylor truncation and floating-point operations

The index formulas imply that the first omitted future center lies in \([28.2,50.656]\) for every table entry, and that every omitted history center is at most \(-9.475\). On the radius-.75 discs the 24 final small survival factors dominate the growth of the omitted cost. The history Gaussian bound remains below \(10^{-200}\). The finite history square root agrees with the real-positive analytic branch. The bound \(10^{14}\) for the eight functions is conservative even at \(x=24.75\). For the logarithm, \(\Re(1+ae^z)>1\) fixes the branch throughout the strip.

I recomputed the Cauchy remainder bounds using first index 33 and geometric ratio \((.1/.75)34/(34-j)\). For \(j=0,\ldots,4\) the respective upper bounds are
\[
 1.532\cdot10^{-15},\quad 5.078\cdot10^{-13},\quad
 8.166\cdot10^{-11},\quad 8.483\cdot10^{-9},\quad
 6.399\cdot10^{-7}.
\]
Each fits its allowance. Every lookup checks the smaller.099 offset. The center is converted back to Arb when computing each serialized radius, so conversion error is included. The added \(10^{-35}\) covers the analytic truncation of the coefficients.

The binary64 code evaluates a midpoint plus a nonnegative radius. Product propagation includes the product of radii. The exact quotient error from interval inputs uses the full distance of the denominator ball from zero. Rounding the quotient in the radius calculation is covered by the \(2^{-48}\) inflation, exceeding the accumulated error from the short positive arithmetic chain. The additive term handles subnormal errors. The small-parameter denominators in the ordinary divided boxes stay above \(10^{-8}\). The box reaching zero uses analytic bounds instead of division by that interval. The tests of endpoint margins have slack far above one final rounding error.

## Integration and tails

The descending Horner loop stores normalized derivatives. In the parameter loop, composing with \(u=v+\ell(c)\) correctly adds the first derivative times the second jet of \(\ell\), and the second jet times \((\ell')^2\). The old arguments remain constant in this loop. The middle integration uses the fourth jet, so the Simpson multiplier is \(24/2880=1/120<.00834\). The subtraction for endpoint interpolation uses the upper half-curvature times width squared divided by four. The fixed left endpoint on each parameter interval ensures \(e^{L+c}/2<.0005\). Adjacent dyadic intervals cover both intermediate ranges, including their common endpoints with the central and short boxes.

In the short-time branch the divided differences use an interval containing the entire segment from \(v\) to \(u\). For \(r\le e^{-14}\), \(w\le-6\), the function \(e^{-e^{-8}/(4r)}/r\) is increasing on the interval, and evaluating at the true endpoint gives less than \(10^{-30}\). The larger computational interval up to \(10^{-6}\) only supplies the shift and the logarithmic factor. The omitted fourth term of the logarithm divided by its argument is bounded by \((ae^{-3})^3/4<10^{-5}\).

I expanded the quadratic at \(\sqrt p=H(v)\) independently. Its residual linear coefficient divided by two is \(HB-fTE\), with the notation of TAILS (4). At \(c=0\) both residuals vanish. On the left the term \(e^w\) cancels the difference of the two history exponentials because \(e^u-e^v=ae^w\). The periodic derivative estimate covers more than one full period. Integrating \(-d'\) over the initial length \(m\) gives the required positive lower bound on \(b\), including for arbitrarily large shifts.

On the right, \(A(w)\ge s r e^v\) absorbs \(s|X(u)-X(v)|\) with more than a factor of two. The first sixteen survival factors give the stated bound at 8 and exponential slope at least 8 thereafter. Splitting the numerator at \(T(w)Y(v)\) yields constants \(2(1.6)^2/.25<21\) and \(4\cdot6^2=144\). In the weighted estimate use \(1-s\le r e^v\) for small \(r\) and \(\min(1,\ell)^2/r\le\min(1,r)\). The quadratic tail remainders after linearization integrate to less than the claimed \(10^{-4}c^2\). Thus both tails fit the computed margins.

Finally, the large-shift argument uses the actual survival profile on its finite window. The bound there applies before minimization, so no positivity of the quadratic coefficient inside that window is assumed. For ordinary shifts the reference profile \(P_{\ell}(v+c)\) translates under the survival update, giving tangency at zero. The integrated inequality telescopes after multiplication by \(e^{-\epsilon z_i}\). The terminal positive part is controlled by prefix failure times the total duration spent, with the fictitious survival factor retained. This permits integration before averaging schedules, as required by the fixed-target quantifier.
