"""Checks for distant shell estimates and discrete radial averages.
Python 3.12 and mpmath 1.4.1. All examples and quadratures are deterministic.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from fractions import Fraction as F
import mpmath as mp
mp.mp.dps = 56
M = mp.mpf


def bounds():
    # Only rational comparisons. Use exp(-x) >= 1-x and
    # log(1+x) >= x/(1+x).
    assert F(194,500)*F(31,32)-F(8*8**4,100**3) > F(1,4)
    assert (1-F(1,10000))*(1-F(4,6*64))*(1-F(1,600)) > F(97,100)
    assert F(1,8)>F(48,10000)
    assert (F(25,29)-F(1,2))/32 > F(1,100)
    assert F(1,29)-F(1,64) > F(1,100)
    assert F(1,29)-F(58,25*128**2)-F(1,100)>F(1,50)
    assert F(1,4)*F(1,5)-F(5,2*128**2) > F(4,100)
    assert F(128**2,32)>3**4
    print('Frequency, shell and angular margins passed')


def cosine_average(d, n, a):
    # Direct angular integration with the scaled first coordinate y.
    mass = lambda y: mp.power(1-y*y/d,M(d-3)/2)
    knots = [0,1,2,4,8,12,16]
    return mp.quad(lambda y: mp.cos(y*mp.sqrt(2*n*a/d))*mass(y),knots)/mp.quad(mass,knots)


def extrema():
    for a in (2-mp.sqrt(2),2+mp.sqrt(2)):
        expected = (2*a-a*a)*mp.exp(-a)
        seq = []
        for n in (512,2048,8192):
            B = cosine_average(n+2,n,a)
            S = cosine_average(n,n,a)
            # Compare direct quadrature with a series of even moments.
            moment = M(1)
            series = M(1)
            for j in range(1,90):
                moment *= -n*a/(j*(n+2*j))
                series += moment
            assert abs(B-series)<M('1e-38')
            assert abs(n*(S-mp.exp(-a))+a*a*mp.exp(-a)) < 10/n
            seq.append(n*(B-mp.exp(-a)))
        assert abs(seq[-1]-expected)<M('0.0003')
        print('Ball multiplier',mp.nstr(expected,14),'observed',*(mp.nstr(v,11) for v in seq))


def layers():
    # No use of Fourier expansion. Compare the ordered-edge definition
    # with the two exponential ball averages, including the jump at R.
    points = [(0,0),(2,0),(4,0),(1,3),(-4,2),(0,2)]
    R = M(2)
    rs = [[mp.sqrt((i-k)**2+(j-l)**2) for i,j in points] for k,l in points]
    m = len(points)
    for q in map(M,['1e-12','0.5','4','24']):
        p = 1+q
        for closed in (False,True):
            keep = lambda r: (r>=R if closed else r>R)
            # Set rho_* V_n = 1 for the algebraic identity in dimension 2.
            rows = [[(r,q/R**2*(R/r)**(2*p)) for r in row if keep(r)] for row in rs]
            s = [sum(w for r,w in row) for row in rows]
            beta = sum(s)/m
            H = -sum(w*mp.log(w/s[i]) for i,row in enumerate(rows) for r,w in row)/(m*beta)
            kl = sum(a*mp.log(a/beta) for a in s)/(m*beta)
            mean = sum(w*(2*q)*mp.log(r/R) for row in rows for r,w in row)/(m*beta)
            assert abs(H-(2*mp.log(R)-mp.log(q)+mp.log(beta)+kl+p/q*mean))<M('1e-42')
            z = [2*q*mp.log(max(R,r)/R) for row in rs for r in row]
            rate = p/q
            L = [sum(mp.gammainc(k+1,rate*t,mp.inf)/rate**(k+1) for t in z)/(m*R**2) for k in range(2)]
            cut = sum(not keep(r) for row in rs for r in row)/(m*R**2)
            assert abs(p*L[0]-q*cut-beta)<M('1e-42')
            assert abs(p*L[1]-q*L[0]-beta*mean)<M('1e-42')
    print('Tail entropy and layer identities passed for both endpoints')


def strips():
    # Exact circular overlap at unit period, deletion length eps.
    for n in (8,32,128):
        q = M(1)/(n*n)
        keep = 1-q
        def overlap(y):
            z = y-mp.floor(y)
            return max(0,keep-z)+max(0,keep+z-1)
        for a in [q/4,q,mp.mpf('0.125'),M('0.5')]:
            assert abs(overlap(a)-1+2*q-max(q-a,0)) < M('1e-46')
        assert abs(mp.quad(overlap,[0,q,1-q,1])-keep**2) < M('1e-45')
    for c in map(M,['0.5','1','1.5','2']):
        d = mp.quad(lambda u: (1-u)*mp.exp(-u),[c,mp.inf])
        assert abs(d+c*mp.exp(-c)) < M('1e-49')
        assert d >= -1/mp.e-M('1e-48')
    print('Strip autocorrelation and the one-sided coefficient', mp.nstr(-1/mp.e,16))


if __name__ == '__main__':
    bounds()
    extrema()
    layers()
    strips()
