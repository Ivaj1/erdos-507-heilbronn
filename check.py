#!/usr/bin/env python3
"""Erdos 507. Exact witness and unrestricted local certificate. Python 3.10+."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import json
from math import comb

if not __debug__:
    raise RuntimeError('Assertions must be enabled')
ROOT = Path(__file__).resolve().parent

class Poly(tuple):
    """Integer coefficients in increasing order. No floating point."""
    def __new__(cls, c):
        v = [c] if isinstance(c, int) else list(c)
        while v and v[-1] == 0:
            v.pop()
        return tuple.__new__(cls, v)

    def __add__(f, g):
        g = Poly(g)
        h = [0] * max(len(f), len(g))
        for t in (f, g):
            for i, a in enumerate(t):
                h[i] += a
        return Poly(h)
    __radd__ = __add__
    def __neg__(f):
        return Poly([-x for x in f])
    def __sub__(f,g):
        return f + (-g)
    def __rsub__(f,g):
        return g + (-f)
    def __mul__(f,g):
        g = Poly(g)
        h = [0] * (len(f)+len(g))
        for i,a in enumerate(f):
            for j,b in enumerate(g):
                h[i+j] += a*b
        return Poly(h)
    __rmul__ = __mul__
    def __pow__(f,k):
        assert k>=0
        h=Poly(1)
        for _ in range(k):
            h=h*f
        return h
    def __call__(f,x):
        a=0
        for c in reversed(f):
            a=a*x+c
        return a
    def rem(f,mod):
        assert mod[-1]==1
        while len(f)>=len(mod):
            f=f-Poly([0]*(len(f)-len(mod))+[f[-1]])*mod
        return f

z=Poly([0,1])
F=z**5+2*z**4-16*z**3+24*z**2+3*z-2
lo,hi=Q(249,1000),Q(250,1000)
assert F(lo)<0<F(hi)
assert 48*lo+3-48*hi*hi>0  # F' positive throughout [lo,hi]
for _ in range(110):
    mid=(lo+hi)/2
    if F(mid)<0: lo=mid
    else: hi=mid
assert F(lo)<0<=F(hi)

def enclosure(f):
    """At the unique root, since 0 < lo < hi < 1."""
    f=Poly(f)
    c=f(lo)
    err=(hi-lo)*sum(i*abs(x) for i,x in enumerate(f))
    return c-err,c+err
def positive(f):
    return enclosure(f)[0]>0
def vanishes(f):
    return not Poly(f).rem(F)
def rot(p):
    x,y=p
    return -y,x
def det(p,t):
    (x,y),(u,v),(s,t)=[p[i] for i in t]
    return (u-x)*(t-y)-(v-y)*(s-x)
def square(p):
    x,y=p
    return x*x+y*y
def trunc(q,m):
    return int(q*m)

S=3+2*z-z**2
B=1+2*z-z**2
C=1+3*z-7*z**2+3*z**3
W=1+z**2
D=2*S*W
G=z*(1-z)**2
assert positive(D) and positive(W)
assert positive(G*10**9-132269528*W)
assert positive(14*W-100*G)
# If t=G/(2W) this is the polynomial in the published disk table.
assert vanishes(sum(c*G**k*(2*W)**(5-k) for k,c in enumerate([-9,103,452,476,3776,976])))
base=[(D,Poly(0)),(2*C,2*C*z),(S*B*(1-z),S*B*(1+z)),(2*S*(1-z**2),4*S*z)]
P=[]
for v in base:
    for _ in range(4):
        P.append(v)
        v=rot(v)

boundary=[]
for i,p in enumerate(P):
    h=D*D-square(p)
    if vanishes(h):
        boundary.append(i)
    else:
        assert positive(h)
assert boundary==[0,1,2,3,12,13,14,15]
triples=list(combinations(range(16),3))
assert len(triples)==comb(16,3)==560
active=[]
for t in triples:
    f=det(P,t)
    sign=1 if positive(f) else -1
    assert positive(sign*f)
    diff=sign*f*W-G*D*D
    if vanishes(diff):
        active.append((t,sign))
    else:
        assert positive(diff)
assert len(active)==28

# Integer grid approximation only for gradient enclosure.
M=10**14
U=[tuple(trunc(f(lo)/D(lo),M) for f in p) for p in P]
for p,u in zip(P,U):
    for f,m in zip(p,u):
        assert positive(2*D+(M*f-m*D)) and positive(2*D-(M*f-m*D))
centre=[372424,92836,507632,844747,882994,469385]
for c,m in zip(centre,[v for i in [4,8,12] for v in U[i]]):
    assert abs(c*M-m*10**6)+2*10**6<M

# The sign-corrected active determinants and the disk slacks 1-|p|^2
# have the following gradients at U/M, multiplied by M. Drop y_0.
rows=[]
for t,sign in active:
    row=[0]*32
    for j,i in enumerate(t):
        a,b=U[t[(j+1)%3]]
        c,d=U[t[(j+2)%3]]
        row[2*i]=sign*(b-d)
        row[2*i+1]=sign*(c-a)
    rows.append(row[:1]+row[2:])
for i in boundary:
    row=[0]*32
    row[2*i]=-2*U[i][0]
    row[2*i+1]=-2*U[i][1]
    rows.append(row[:1]+row[2:])
assert len(rows)==36 and all(len(r)==31 for r in rows)

weights=json.loads((ROOT/'dual.json').read_text())
assert len(weights)==62
L=10**10
errors=[]
for k,w in enumerate(weights):
    assert len(w)==36 and all(type(a)==int and a>=0 for a in w)
    assert sum(w)<391*L
    j=k//2
    sign=1 if k%2==0 else -1
    err=sum(abs(sum(w[i]*rows[i][h] for i in range(36))
                -(sign*L*M if h==j else 0)) for h in range(31))
    # Each determinant gradient has only six potentially nonzero entries.
    # Each such entry has error < 4/M, likewise for the two disk entries.
    err+=24*sum(w)
    assert 1000*err < L*M
    errors.append(err)
assert 391*1000 < 400*999
assert Q(1,400)-Q(4,2048)>Q(1,2000)
assert Q(8,2048)+Q(4,2048**2)<Q(13226952,10**8)
assert Q(201,10**6)<Q(1,2048)

# Rational witness rounded inward, also checked independently in the Lean file.
N=10**18
Y=[tuple(trunc(f(lo)/D(lo),N) for f in p) for p in P]
# For boundary coordinates any possible ambiguity from the tiny root interval
# is immaterial, because membership below is checked directly.
assert len(set(Y))==16 and all(square(p)<=N*N for p in Y)
assert all(rot(p) in Y for p in Y)
best=min(abs(det(Y,t)) for t in triples)
assert Q(best,2*N*N)>Q(66134764310952,10**15)
assert Y==[tuple(p) for p in json.loads((ROOT/'points16.json').read_text())['numerators']]
assert int(json.loads((ROOT/'points16.json').read_text())['denominator'])==N
a,b=enclosure(G)
c,d=enclosure(W)
print('root z bracket x 10^25', int(lo*10**25),int(hi*10**25)+1)
print('area bracket x 10^25',int(a*10**25/(2*d)),int(b*10**25/(2*c))+1)
print('algebraic triples',len(triples),'active',len(active),'boundary',len(boundary))
print('dual vectors',len(weights),'max weight sum x 10^10', max(map(sum,weights)))
print('upper bound for max residual x 10^10',max(errors)//M+1)
print('rational doubled area numerator',best,'denominator',N*N)
print('rational minimum area',Q(best,2*N*N))
print('OK')

