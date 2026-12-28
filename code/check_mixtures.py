"""Checks for multiplier extrema, the tilt, and the critical coefficient.

mpmath 1.4.1, fixed parameters. The numerical checks are diagnostics.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from fractions import Fraction as F
import mpmath as mp

mp.mp.dps=60
M=mp.mpf

def peak(lam):
    def h(b):
        u=lam/2
        return u*b**u*mp.gammainc(2-u,b,mp.inf)
    def g(b):
        return b*b*mp.exp(-b)
    lo,hi=M(0),M(2)
    for _ in range(142):
        b=(lo+hi)/2
        if h(b)>g(b):lo=b
        else:hi=b
    b=(lo+hi)/2
    val=h(b)
    assert abs(g(b)-val)<M("1e-39")
    assert 0<val<min(lam/2,4*mp.exp(-2))
    assert max(h(b*M("0.99")),h(b*M("1.01")))<val
    # Direct integral on z, with a tail bounded either by exp(-lam z)
    # or by the incomplete integral of u exp(-u).
    end=min(M(145)/lam,mp.log(180/b)/2)
    knots=sorted(set([M(0),end]+[x for x in [mp.log(2/b)/2,1/lam,4/lam,end/2]
                                 if 0<x<end]))
    val2=mp.quad(lambda z:lam*mp.exp(-lam*z)*g(b*mp.exp(2*z)),knots)
    assert abs(val-val2)<M("1e-40")
    # Test the stationarity identity away from its zero.
    for x in (b/2,b+M(1)/4):
        assert abs(x*mp.diff(h,x)-lam*(h(x)-g(x))/2)<M("1e-46")
    print('lambda',mp.nstr(lam,8),'argmax',mp.nstr(b,13),'maximum',mp.nstr(val,13))

def margins():
    # 1.16 = 1+4/25. Lower bound log x by 2(x-1)/(x+1) for x>=1.
    assert F(2*4,4*54)-F(2*29,25*128**2)>F(36,1000)
    assert F(2*4,4*54)-F(1,64)>F(19,1000)
    assert F(25,29)-F(1,2)>F(36,100)
    assert F(36,100*32)>F(1,100)
    # For the large-q range use sqrt(e) < 5/3, exp(1/256) < 256/255.
    assert (F(256,255)*F(5,3))**4*(F(1,64)+F(1,128**4))<F(7,10)**4
    assert (3*F(256,255))**4*F(32,128**2)<F(7,10)**4
    # The second tilted exponent tau - log(1+2tau)/2 is at most
    # tau^2/(1+2tau) for -4*10^-4 <= tau <= 0 by one integration.
    assert 1/(1-F(8,10000))<3 and F(48,10000)<F(1,8)
    print('Rational frequency and tilt margins passed')

def debt():
    # Directly integrate centered exponential moments for monotone step
    # profiles P. The staircase attains its lower endpoint at a step at t=1.
    profiles=[[(M(1),M(1))],[(M(3)/7,M(1)/3),(M(5)/7,M(1)/2),(M(4),M(1)/6)],
              [(M(2),M(2)/3),(M(5),M(1)/3)]]
    for levels in profiles:
        assert abs(sum(w for _,w in levels)-1)<M('1e-55')
        cuts=[M(0)]+[a for a,_ in levels]
        result=M(0)
        for left,right in zip(cuts,cuts[1:]):
            value=sum(w for a,w in levels if a>=right)
            result+=value*mp.quad(lambda t:(t-1)*mp.exp(-t),[left,right])
        assert abs(result+sum(w*a*mp.exp(-a) for a,w in levels))<M("1e-52")
        assert -1/mp.e-M("1e-52")<=result<=0
        if len(levels)==1:assert abs(result+1/mp.e)<M("1e-52")
    # Check the removable singularity in the integrated radius error
    # when q=p-1 can be arbitrarily small, even at fixed n.
    for lam in map(M,["1e-80","1e-6","0.5","100","1e6"]):
        c=1+2/lam
        exact=1/c+1/c**2
        assert exact<=2*lam/(1+lam)
        assert exact/lam<=2/(1+lam)
    print("Monotone covariance and integrated-error checks passed")

if __name__=='__main__':
    margins()
    for lam in map(M,["0.00001","0.1","1","2","4","16","64","1000"]):
        peak(lam)
    debt()
    print("All checks passed")
