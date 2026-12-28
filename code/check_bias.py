"""Exact arithmetic tests for the biased-mean arguments.

Test the change of measure and event bounds on induced subgraphs using
dyadic surrogates for exp(-nu), then check the ceilings in the threshold
construction by bounding their logarithms.  No third-party packages.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from fractions import Fraction as F
from itertools import combinations

def matching(a, edges):
    # A recursive vertex split, independent of the transform in check_selection.
    if len(a)<2:
        return 0
    x,*rest=a
    best=matching(rest,edges)
    for y in rest:
        if (x,y) in edges:
            best=max(best,1+matching([v for v in rest if v!=y],edges))
    return best

def finite():
    total=event=renyi=0
    for n in (4,5,6,7):
        pairs=list(combinations(range(n),2))
        graphs=[set(),set(pairs),
                {(x,y) for x,y in pairs if x%2==y%2},
                {(x,y) for x,y in pairs if x==0},
                {(x,y) for x,y in pairs if (x+1-y)%n==0 or (y+1-x)%n==0},
                {(x,y) for x,y in pairs if (7*x+13*y+3*x*y)%11<5}]
        for g in graphs:
            for m in range(2,n+1):
                samples=list(combinations(range(n),m))
                nu=[matching(s,g) for s in samples]
                h=len(samples)
                # Include absolutely continuous laws with zeros.
                for w in ([1]*h, [1+(3*i)%7 for i in range(h)],
                          [int(x==min(nu)) for x in nu],
                          [int(i==0) for i in range(h)]):
                    p=[F(x,sum(w)) for x in w]
                    # 2^{-nu} = (2^{-k nu})^{1/k}.
                    z=[F(1,2**x) for x in nu]
                    mean=sum(x*y for x,y in zip(z,p))
                    for k in (1,2,5):
                        v=[x**k for x in z]
                        y=sum(d*e for d,e in zip(p,v))
                        u=sum(v)/h
                        assert mean**k<=y
                        # Take the q-th power of Holder's bound using v<=1.
                        for q in (2,3,5):
                            mom=h**(q-1)*sum(x**q for x in p)
                            assert y**q<=mom*u**(q-1)
                            renyi+=1
                    for level in (mean,F(1,2),F(3,4),F(7,8),F(1,4)):
                        if level>mean:continue
                        # A contains every sample with value > level^2.
                        # Treat equality as outside and level=1 separately.
                        if level==1:
                            assert all(not p[i] or z[i]==1 for i in range(h))
                            continue
                        mass=sum(x for x,y in zip(p,z) if y>level**2)
                        assert mass>=level/(1+level)
                        event+=1
                    total+=1
    print("Fixed-size sampling laws",total,"event inequalities",event,
          "integer-order tests",renyi)

def rare_atom():
    # Test the power-convexity step on mixtures including its endpoints.
    count=0
    for H in (1,2,5,30,10**3,10**12):
        for lam in (F(0),F(1,10**9),F(1,7),F(1,2),F(1)):
            mass=lam+(1-lam)/H
            rest=(1-lam)/H
            for q in (2,3,4,7):
                power=H**(q-1)*(mass**q+(H-1)*rest**q)
                assert 1<=power<=1+lam*(H**(q-1)-1)
                count+=1
    print("Rare-atom power inequalities",count)

def check_scales():
    count=0
    for root in (4,5,6,8):
        n=root**4
        # e>2. Thus 2^{-n^2} is an upper bound for the ceiling error.
        # Test the exact variance/union estimate before simplifying.
        theta=2*F(3,8)**n
        for ell in (2,3,4,5):
            if n%ell:continue
            variance=F(2*(ell-1),ell**2*(n+2))
            gap=(F(root,root-1)**2-1)/ell
            assert ell*variance/gap**2 < F(1,2)
            for b in (F(1,7),F(1),F(5),F(27,2)):
                L0=b*n+root**3
                assert L0+1<=n**2
                # M <= (L0+1)e^{n^2}, so log M <= 2 n^2.
                # h/M <= H and exp(-2 n^2)*h <= (L0+1)*H*2^{-n^2}.
                H=1+2*(ell-1)*n*n
                assert (L0+1)*H < (1 << (6*n))
                assert 6*n<=n*n
                # lambda*H*exp((q-1)h) <= e^{-bn}
                # follows from (1-theta)L0 >= bn + log H + 1.
                t=H.bit_length()
                assert H < (1 << t)
                assert (1-theta)*L0 >= b*n+t+1
                count+=1
    print("Log-scale parameter checks",count)

def obstruction():
    # Failure of any KL-only analogue at the level of a bounded observable.
    # M=2^32, a space of cardinality 2^M, one atom has Z=1.
    # Q gives this atom at least 2^-128.  KL/M <= 2^-128 log 2.
    # Compare exponents, never construct the sample space.
    M=1<<32
    a=128
    b=64
    lam=F(1,1<<a)
    assert M>a and M*lam<F(1,1<<b)
    print("Abstract rare-atom check passed")

if __name__=="__main__":
    finite()
    rare_atom()
    check_scales()
    obstruction()
    print("All checks passed")
