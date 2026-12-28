"""Exact finite checks for the matching and Gaussian selection estimates.
Run with Python 3.10+ without -O. Only the standard library is used.
"""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

import sys
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial, prod

def partial(x,k=12):
    return sum(Q(x)**i/factorial(i) for i in range(k+1))

def constants():
    # Bound kappa on either side via 1.648 < exp(1/2) < 1.649.
    lo=partial(Q(1,2))
    hi=lo+2*Q(1,2)**13/factorial(13)
    assert (1-1/lo)**2/(2*hi**4)>Q(1,100)
    assert (1-1/hi)**2/(2*lo**4)<Q(1,90)
    assert lo**2>Q(8,3)
    # t>=4. The row-sum constant is decreasing in a.
    # log 4 > 4/3, by bounding exp(2/3) < 2.
    assert partial(Q(2,3))+2*Q(2,3)**13/factorial(13)<2
    a=Q(8,3)
    assert 3*a/((a-Q(1,3))*partial(a))<Q(1,4)
    assert Q(3,4)*2*a/(2*a-Q(1,3))<1
    assert partial(7)>400
    print("Rational envelopes passed")

def graph_tests(n):
    """Form the union of all events witnessing a matching of each size."""
    pairs=list(combinations(range(n),2))
    lim=1 << len(pairs)
    sets=range(1 << n)
    size=[sum(1 << s for s in sets if s.bit_count()==j) for j in range(n+1)]
    # For each edge mask, store a bitset of the vertex subsets containing
    # the endpoints of that mask if and only if its edges are disjoint.
    index=[(1<<i)|(1<<j) for i,j in pairs]
    layers=[[0]*lim for _ in range(n//2+1)]
    for j in range(1,n//2+1):
        for arr in combinations(range(len(pairs)),j):
            m=sum(1<<e for e in arr)
            end=0
            for e in arr:end|=index[e]
            if end.bit_count()!=2*j:continue
            layers[j][m]=sum(1<<s for s in sets if s&end==end)
        # Boolean subset transform over edges, computing existence for
        # every graph simultaneously, without a matching recursion.
        g=layers[j]
        for i in range(len(pairs)):
            b=1<<i
            for m in range(lim):
                if m&b:g[m]|=g[m^b]
    # -log E exp(-nu) >= 1 - E (3/8)**nu >= scale/90.
    # This last stronger test is only asserted for n<=6.
    scale=8**(n//2)
    w=[scale*(8-3)*3**(j-1)//8**j for j in range(1,n//2+1)]
    for m in range(lim):
        a=max(i for i in range(1,n+1) if size[i]&~layers[1][m])
        for j in range(2,n+1):
            indep=(size[j]&~layers[1][m]).bit_count()
            assert indep*a**j<=comb(a,j)*n**j
            deficit=sum(c*(x[m]&size[j]).bit_count() for c,x in zip(w,layers[1:]))
            assert 90*a*n*deficit >= scale*comb(n,j)*(j-1)*min(a*n,j*(n-a))
    return lim,lim*(n-1)

def det(mat):
    # Integer fraction-free elimination with pivoting.
    a=[row[:] for row in mat]
    n=len(a)
    if n==0:return 1
    sign=u=1
    for k in range(n-1):
        if not a[k][k]:
            r=next((i for i in range(k+1,n) if a[i][k]),None)
            if r is None:return 0
            a[r],a[k]=a[k],a[r]
            sign*=-1
        pivot=a[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                v=a[i][j]*pivot-a[i][k]*a[k][j]
                assert v%u==0
                a[i][j]=v//u
        u=pivot
    return sign*a[-1][-1]

def traces(a,n):
    out=[0]
    b=a
    for _ in range(n):
        out.append(sum(row[i] for i,row in enumerate(b)))
        b=[[sum(x*y for x,y in zip(r,c)) for c in zip(*a)] for r in b]
    return out

def minor_test(x,y,m):
    # Dimension 2, t=m log 2. Scale each block by 2**(m*diameter**2)
    # so every entry, product and minor can be evaluated over the integers.
    def gram(v):
        h=(max(v)-min(v))**2
        return [[1<<(m*(h-(i-j)**2)) for j in v] for i in v]
    a,b=gram(x),gram(y)
    pts=list(product(range(len(x)),range(len(y))))
    n=len(pts)
    u,v=traces(a,n),traces(b,n)
    coeff=[1]
    num=0
    for j in range(1,n+1):
        z=sum((-1)**(i-1)*u[i]*v[i]*coeff[j-i] for i in range(1,j+1))
        assert z%j==0
        coeff.append(z//j)
        total=0
        for s in combinations(pts,j):
            val=det([[a[i][k]*b[h][l] for k,l in s] for i,h in s])
            assert val>=0
            total+=val
            num+=1
        assert total==coeff[j]
    return num

if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError("Assertions must be enabled")
    constants()
    records=[graph_tests(n) for n in range(2,7)]
    print("Graphs",sum(x for x,y in records),"graph-size pairs",sum(y for x,y in records))
    c=sum(minor_test(x,y,m) for x,y in [((0,1,2),(-1,0,1)),((0,0,2),(0,1,3)),
                    ((1,3),(-1,0,2,3)),((0,2,4),(0,0,0))] for m in (1,7,30))
    print("Integer-scaled nonempty Gaussian principal minors",c)
    print("All checks passed")
