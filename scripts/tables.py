"""Rigorous root bracket and real Taylor coefficients for the finite checks."""
from flint import arb, arb_series, ctx
import sys
ctx.prec = 144
ctx.cap = 33
pi = arb.pi()
rootpi = pi.sqrt()
h = arb("0.4752505127759957702332", "1e-21")

def stationary(step):
    cost = arb(0)
    deriv = arb(0)
    for i in range(-7*64, 13*64):
        v = arb(i)/64
        t = v.exp()
        z = 1/(2*t.sqrt())
        mass = t*z.erf()+(t/pi).sqrt()*(-z*z).exp()-z.erfc()/2
        slope = -1/step
        for k in range(1,49):
            u = z*(k*step/2).exp()
            s = u.erf()
            mass *= s
            slope += k*u*(-u*u).exp()/(s*rootpi)
        cost += mass
        deriv += mass*slope
    left = arb(-7).exp()/(arb(1)/64).expm1()
    return (cost+left)/64/step, (deriv-left/step)/64/step

def point(v):
    t = (v/2).exp()
    z = 1/(2*t)
    s = z.erf()
    a = t*t*s+t/rootpi*(-z*z).exp()+(s-1)/2
    return a, s

def coefficients(index):
    v = arb_series([arb(index)/16, 1])
    a,s = point(v)
    future = arb_series([0])
    # Stop only after at least 56 factors and at real argument >= 26.
    for k in reversed(range(max(56, (430-index)*2//15 + 3))):
        cost,survival = point(v+k*h)
        future = cost+survival*future
    hist = arb_series([1])
    for k in range(1, max(1,(index+136)*2//15+3)):
        z = (-(v-k*h)/2).exp()/2
        hist *= z.erf()
    d = 3*((-v/5).exp()+(v/2).exp())/2
    x = d-future
    y = d*hist.sqrt()
    z = (d+future)*hist
    r = v.exp()
    ell = (1+h.expm1()*r).log()
    return a,s,s.sqrt(),x,y,z,ell,r

def encode(x, j):
    mid = float(x.mid())
    radius = float((x-arb(mid)).abs_upper())*1.0000001 + 1e-35
    assert radius <= 1e-10*5**j*max(1,abs(mid)), x
    return f'{mid!r} {radius!r}'

if __name__ == '__main__':
    for step in [h.lower(), h.upper(), h]:
        print(step, stationary(step), file=sys.stderr, flush=True)
    for i in range(-384,385):
        for f in coefficients(i):
            print(' '.join(encode(f[j], j) for j in range(ctx.cap)))
