"""Numerical phase integration, separate from the interval certificate.

Integrate the forward recurrence directly. The trial gaps are h plus
a periodic vector of offsets. The derivative varies all gaps together.
"""

from mpmath import mp

mp.dps = 60
h0 = mp.mpf("0.4752505127759957702332")
rootpi = mp.sqrt(mp.pi)


def recurrence(h, offsets, order):
    gaps = [h + k for k in offsets]
    length = sum(gaps)
    n = len(gaps)
    points, weights = mp.gauss_quadrature(order, "legendre")
    total = deriv = mp.mpf(0)
    for node, weight in zip(points, weights):
        phase = (node+1)/2
        z = -8 + phase*length
        rows = []
        while z < 20:
            rows.append(z)
            z += gaps[(len(rows)-1) % n]
        cost = slope = mp.mpf(0)
        for j in reversed(range(len(rows))):
            t = mp.exp(rows[j])
            arg = mp.mpf("0.5")/mp.sqrt(t)
            a = mp.erf(arg)
            g = mp.exp(-arg**2)/rootpi
            slope = (t*a-arg*g*cost)*(j+n*phase)+a*slope
            cost = t*a + mp.sqrt(t)*g - (1-a)/2 + a*cost
        total += weight*cost/2
        deriv += weight*slope/2
    # The fictitious periods preceding log-time -8+phase*length
    # fail with probability one up to a superexponentially small error.
    extra = [mp.exp(-8+sum(gaps[:j]))/length for j in range(n)]
    total += sum(extra)
    deriv += sum(t*(j-n/length) for j, t in enumerate(extra))
    return total, deriv


def check():
    for sign in (-1, 1):
        step = h0+sign*mp.mpf("1e-21")
        values = [recurrence(step, (0,), order) for order in (16, 32)]
        cost, slope = values[-1]
        print(sign, "cost", mp.nstr(cost, 30), "derivative", mp.nstr(slope, 12),
              "quadrature change", mp.nstr(max(abs(x-y) for x, y in zip(*values)), 4))
        assert abs(cost-mp.mpf("1.7889124829163964")) < mp.mpf("1e-14")
        assert sign*slope > mp.mpf("3.1e-21")
    for pattern in (("0.01", "-0.01"), ("0.2", "-0.2"), ("0.4", "0", "-0.4"),
                    ("-0.4", "0", "0.4"), ("0.8", "-0.4", "-0.4")):
        delta = recurrence(h0, list(map(mp.mpf, pattern)), 32)[0]-cost
        print(pattern, "excess cost", mp.nstr(delta, 15))
        assert delta > 0


if __name__ == "__main__":
    check()
