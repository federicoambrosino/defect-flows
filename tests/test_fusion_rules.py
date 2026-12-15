"""Independent category and channel-level checks. Run with python -m pytest -s tests/test_fusion_rules.py.
All the equalities below are exact. No stored PASS flag or modular witness is used."""
import sys
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from flint import fmpq_poly as Poly, fmpq, fmpz_poly
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from e8defects import quiver as I, claims as c8
from e7defects import tim, gquiver as T, claims as c7

C8=[(7,8,1,8,-1,0,0),(6,8,2,7,-1,8,-2),(5,8,3,6,-1,7,-2),
    (4,8,4,5,-1,6,-2),(1,8,6,8,-6,8,16),(3,1,1,1,-1,0,0),(2,8,5,1,-3,8,-9)]
C7=[(6,7,1,7,-1,0,0),(1,7,5,7,-5,1,10),(5,7,2,6,-1,7,-2),
    (4,7,3,5,-1,6,-2),(3,1,1,1,-1,0,0),(2,7,4,1,-3,7,-8)]
neighbours={1:[3],2:[4],3:[1,4],4:[2,3,5],5:[4,6],6:[5,7],7:[6,8],8:[7]}


if not __debug__:raise RuntimeError("Assertions required")
X=Poly([0,1])
one=Poly([1])
zero=Poly()
def Kac(p,q,l):
    r,s=l
    return Q((q*r-p*s)**2-(p-q)**2,4*p*q)
def paths(a,b,n):
    return range(1+abs(a-b),min(a+b-1,2*n-a-b-1)+1,2)
class Model:
    def __init__(self,n):
        self.n=n
        p,q=(3,4) if n==8 else (4,5)
        self.labels=[(1,s) for s in range(1,q)]
        if n==7:self.labels.extend([(2,2),(2,1)])
        self.V=range(len(self.labels))
        self.h=[Kac(p,q,x) for x in self.labels]
        self.order=32 if n==8 else 80
        self.step=1 if n==8 else 2
        self.phi=Poly(fmpz_poly.cyclotomic(self.order))
        self.fus={}
        for a,b in product(self.V,repeat=2):
            r,s=self.labels[a]
            u,v=self.labels[b]
            prod=set(product(paths(r,u,p),paths(s,v,q)))
            self.fus[a,b]=[i for i,(x,y) in enumerate(self.labels) if (x,y) in prod or (p-x,q-y) in prod]
        self.arrows={(a,b) for b in self.V for a in self.fus[1,b]}
        # Ising spin and Fibonacci factors, determined by the Kac fusion table.
        self.labels2=[(0,0),(1,0),(2,0)] if n==8 else [(0,0),(2,1),(0,1),(2,0),(1,1),(1,0)]
        self.sq=self.w(self.order//8)+self.w(-self.order//8)
        self.invphi=self.w(8)+self.w(-8)-1 if n==7 else None
        self.stats=[0,0,0]
    def w(self,k):return X**(k%self.order)%self.phi
    def cv(self,z):
        return sum((fmpq(r.numerator,r.denominator)*self.w(i*self.step) for i,r in enumerate(z.c) if r),zero)
    @lru_cache(None)
    def G(self,a,b,c,d,e,f):
        # ((a b)_e c)_d re-expanded in (a (b c)_f)_d. Non-admissible entries are zero.
        if e not in self.fus[a,b] or d not in self.fus[e,c] or f not in self.fus[b,c] or d not in self.fus[a,f]:return zero
        (i,j,k,l,m,r),(u,v,w,x,y,z)=zip(*(self.labels2[t] for t in [a,b,c,d,e,f]))
        val=one
        if i==j==k==l==1:val=self.sq/2*(-1 if m==r==2 else 1)
        if (i,j,k,l) in [(1,2,1,2),(2,1,2,1)]:val=-one
        if u==v==w==x==1:
            val=val*(one if (y,z)==(1,0) else (-1 if y==z==1 else 1)*self.invphi)
        return val%self.phi
    @lru_cache(None)
    def R(self,a,b,c,sign=1):
        assert c in self.fus[a,b]
        h=self.h[:]
        # The product gauge has integral shifts +2 for epsilon and +1 for sigma.
        if self.n==7:h[1]+=2;h[4]+=1
        k=(h[c]-h[a]-h[b])*self.order/2
        assert k.denominator==1
        return self.w(sign*int(k))
    def category(self):
        F=self.G
        V=self.V
        R=self.R
        N=self.fus
        ph=self.phi
        penta=hexa=scalar=0
        for a,b in product(V,repeat=2):
            assert set(N[a,b])==(I.FUS[a,b] if self.n==8 else set(tim.CAT.fusion(a,b)))
            for c in N[a,b]:
                if self.n==8:assert R(a,b,c)==self.cv(I.R(a,b,c))
                else:assert tim.CAT.R_exp(a,b,c)==self.h[c]-self.h[a]-self.h[b]+2*((c==1)-(a==1)-(b==1))+(c==4)-(a==4)-(b==4)
        for a,b,c in product(V,repeat=3):
            for e in N[a,b]:
                for d in N[e,c]:
                    for f in N[b,c]:
                        if d not in N[a,f]:continue
                        code=I.F if self.n==8 else tim.CAT.F_
                        assert self.cv(code(a,b,c,d,e,f))==F(a,b,c,d,e,f)
                        scalar+=1
                    for g in N[a,b]:
                        if d in N[g,c]:
                            # In these gauges inverse recoupling has the reversed outer labels.
                            assert sum((F(a,b,c,d,e,f)*F(c,b,a,d,f,g) for f in N[b,c]),zero)%ph==int(g==e)
                    for f in N[a,c]:
                        if d not in N[b,f]:continue
                        for sign in (1,-1):
                            lhs=sum((F(a,b,c,d,e,t)*R(a,t,d,sign)*F(b,c,a,d,t,f)
                                     for t in N[b,c] if d in N[a,t]),zero)
                            rhs=R(a,b,e,sign)*F(b,a,c,d,e,f)*R(a,c,f,sign)
                            assert (lhs-rhs)%ph==0,(a,b,c,d,e,f)
                            hexa+=1
                    for j in V:
                        for g in N[d,j]:
                            for l in N[c,j]:
                                for m in N[b,l]:
                                    if g not in N[a,m]:continue
                                    lhs=sum((F(a,b,c,d,e,t)*F(a,t,j,g,d,m)*F(b,c,j,m,t,l) for t in N[b,c]),zero)
                                    rhs=F(e,c,j,g,d,l)*F(a,b,l,g,e,m)
                                    assert (lhs-rhs)%ph==0,(a,b,c,j,e,d,g,l,m)
                                    penta+=1
        print(f'E{self.n} Kac products and R phases, {scalar} allowed recouplings, {penta} pentagon and {hexa} signed hexagon entries passed')
        assert self.arrows==set(I.ARROWS if self.n==8 else tim.CAT.arrows)
        count=0
        for c,d in product(V,repeat=2):
            for b in N[c,d]:
                for dp in N[1,d]:
                    for a in set(N[c,dp]) & set(N[1,b]):
                        cf=self.right(c,d,b,dp,a)
                        expected=R(dp,c,a)*R(d,c,b,-1)*F(1,d,c,a,dp,b)%ph
                        assert cf==expected,(a,b,c,d,dp)
                        if self.n==7:assert self.cv(tim.CAT.Rratio(dp,c,a,d,b))==R(dp,c,a)*R(d,c,b,-1)%ph
                        count+=1
        print('  direct transport through the left strand equals the code ratio on all',count,'channels')
    @lru_cache(None)
    def right(self,c,d,b,dp,a):
        # Do not use the production R-ratio or production F. Reassociate, braid x across c and undo the reassociation.
        return sum((self.G(1,c,d,a,e,b)*self.R(1,c,e)*self.G(d,1,c,a,dp,e)
                    for e in self.fus[1,c] if a in self.fus[e,d]),zero)%self.phi
    def read(self,A):
        assert set(A.h)==self.arrows
        out={}
        for (a,b),M in A.h.items():
            assert (M.m,M.n)==(A.dims[a],A.dims[b]) and M.den>0
            for k,plane in enumerate(M.planes):
                if plane.is_zero():continue
                term=self.w(k*self.step)/M.den
                for pos,value in enumerate(plane.entries()):
                    if value:
                        i,j=divmod(pos,M.n)
                        key=(b,j,a,i)
                        out[key]=out.get(key,zero)+term*value
        return out
    def check(self,A,B,Z):
        # Build product directly on individual basis kets. Track every nonzero coordinate
        # and reject any extra entries, including entries in the wrong tensor order.
        L,R=self.read(A),self.read(B)
        actual=self.read(Z)
        def outgoing(dct):
            d={}
            for (s,j,t,i),v in dct.items():d.setdefault((s,j),[]).append((t,i,v))
            return d
        L,R=outgoing(L),outgoing(R)
        basis=[{} for _ in self.V]
        for c,d in product(self.V,repeat=2):
            for i,j in product(range(A.dims[c]),range(B.dims[d])):
                for b in self.fus[c,d]:basis[b][c,i,d,j]=len(basis[b])
        assert tuple(map(len,basis))==Z.dims
        self.stats[0]+=1
        self.stats[1]+=sum(Z.dims[a]*Z.dims[b] for a,b in self.arrows)
        self.stats[2]+=len(actual)
        def subtract(k,v):
            val=(actual.get(k,zero)-v)%self.phi
            if val:actual[k]=val
            else:actual.pop(k,None)
        for b,block in enumerate(basis):
            for (c,i,d,j),col in block.items():
                for a in self.fus[1,b]:
                    for cp,ip,v in L.get((c,i),[]):
                        if a in self.fus[cp,d]:
                            subtract((b,col,a,basis[a][cp,ip,d,j]),self.G(1,c,d,a,cp,b)*v)
                    for dp,jp,v in R.get((d,j),[]):
                        if a in self.fus[c,dp]:
                            subtract((b,col,a,basis[a][c,i,dp,jp]),self.right(c,d,b,dp,a)*v)
        assert not actual,next(iter(actual.items()),None)
    def products(self):
        n=self.n
        ctx=c8.Context() if n==8 else c7.Context()
        ctx.require(*range(1,n+1))
        D=ctx.T
        def prod(A,B):
            Z=I.fuse(A,B) if n==8 else T.fuse(A,B)
            self.check(A,B,Z)
            return Z
        def rot(a,k):
            A=D[a]
            B=A.shift(k)
            assert self.read(B)=={key:z*self.w(k*self.step if n==7 or key[2]==1 else 0)%self.phi for key,z in self.read(A).items()}
            return B
        for a,b,s,c,t,d,u in C8 if n==8 else C7:
            prod(rot(b,s),rot(c,t))
            if d:
                S=rot(d,u)
                if n==7:prod(ctx.J,S)
        for a in range(1,n+1):
            prod(rot(a,1),rot(a,-1))
            nb=neighbours[a] if a!=n else [n-1]
            P=D[nb[0]]
            for b in nb[1:]:P=prod(P,D[b])
        if n==8:
            for v in (-1,1):prod(D[8],rot(1,v*18))
        else:
            for a in (2,5,7):prod(ctx.J,D[a])
            prod(rot(1,-4),rot(1,4))
            prod(D[7],rot(7,-18))
        # Exercise every simple sector simultaneously, all arrows and rectangular
        # multiplicity spaces, with distinct rational values on each input entry.
        def fixture(offset):
            dims=[(i+offset)%3+1 for i in self.V]
            h={}
            for a,b in sorted(self.arrows):
                rows=[[offset*1000+100*a+10*b+i*3+j for j in range(dims[b])] for i in range(dims[a])]
                h[a,b]=I.QMat.from_entries(rows) if n==8 else T.FMat.from_entries(tim.F40,rows)
            return I.Rep(dims,h) if n==8 else T.Rep(tim.CAT,dims,h)
        prod(fixture(1),fixture(2))
        print(f'E{n}: {self.stats[0]} products matched, {self.stats[1]} matrix entries including zeros, {self.stats[2]} nonzero')

@pytest.mark.parametrize("n, expected", [(8, (24, 918790, 40406)), (7, (28, 23918, 4863))])
def test_fusion_rules(n, expected):
    model = Model(n)
    model.category()
    model.products()
    assert tuple(model.stats) == expected


@pytest.mark.parametrize("n", [8, 7])
def test_recover_diagram_from_products(n):
    """Enumerate simple graph neighbours without consulting the proposed edge list."""
    from itertools import combinations
    model = Model(n)
    claims = c8 if n == 8 else c7
    ctx = claims.Context()
    ctx.require(*range(1, n+1))
    dims = {a: obj.dims for a, obj in ctx.T.items()}

    def multiply(left, right):
        return tuple(sum(left[i]*right[j] for i, j in product(model.V, repeat=2)
                         if k in model.fus[i, j]) for k in model.V)

    options = []
    for a in sorted(dims):
        square = multiply(dims[a], dims[a])
        candidates = []
        for size in range(n):
            for adjacent in combinations(sorted(set(dims) - {a}), size):
                term = tuple(int(i == 0) for i in model.V)
                for b in adjacent:
                    term = multiply(term, dims[b])
                for constant in ([0] if n == 8 else [0, 3]):
                    if all(term[i] + int(i == constant) == square[i] for i in model.V):
                        candidates.append((constant, adjacent))
        options.append(candidates)
    solutions = [s for s in product(*options) if all(
        (i+1 in s[j][1]) == (j+1 in s[i][1]) for i, j in product(range(n), repeat=2))]
    assert len(solutions) == 1
    for a, (constant, adjacent) in enumerate(solutions[0], start=1):
        assert adjacent == tuple(sorted(claims.NBR_ORDER[a]))
        assert constant == (3 if n == 7 and claims.TWIST[a] else 0)
