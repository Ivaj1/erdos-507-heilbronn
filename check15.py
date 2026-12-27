#!/usr/bin/env python3
"""Cantrell 15: a square system for the exact point and its local certificate."""
from itertools import combinations
from pathlib import Path
from fractions import Fraction as Q
import json
if not __debug__: raise RuntimeError('Assertions must be enabled')
ROOT=Path(__file__).resolve().parent
pairs=[(0,6),(1,4),(13,2),(7,3),(5,12),(8,11),(14,9)]
boundary=[0,3,6,7,8,11]
contact=[(0,1,14),(0,5,8),(0,6,10),(0,8,10),(1,4,8),(1,4,11),
         (1,5,11),(1,7,10),(1,13,14),(2,3,12),(2,4,9),(2,5,14),
         (3,4,10),(3,5,14),(3,9,14),(3,11,12),(4,6,9),(4,8,12),
         (5,7,8),(5,7,13),(6,10,11),(6,11,12),(7,9,12),(7,9,14),(9,12,13)]
signs=[-1,-1,1,1,1,1,1,-1,1,1,1,-1,-1,1,1,-1,-1,1,1,1,1,-1,1,1,-1]
reflect={10:10}
for i,j in pairs:
    reflect[i]=j
    reflect[j]=i
def image(t):
    return tuple(sorted(reflect[i] for i in t))
reps=[(t,s) for t,s in zip(contact,signs) if t<=image(t)]
rim=[i for i in boundary if i<reflect[i]]
def points(u):
    v=[None]*15
    for j,(i,k) in enumerate(pairs):
        v[i]=(u[2*j],u[2*j+1])
        v[k]=(u[2*j],-u[2*j+1])
    v[10]=(u[14],0)
    return v
def det(p,t):
    (x,y),(u,v),(s,t)=[p[i] for i in t]
    return (u-x)*(t-y)-(v-y)*(s-x)
def norm(p):
    x,y=p
    return x*x+y*y
def fun(u):
    p=points(u)
    return [s*det(p,t)-u[15] for t,s in reps]+[1-norm(p[i]) for i in rim]
def jac(u):
    # Central finite differences are exact on these quadratic polynomials.
    ans=[]
    for j in range(16):
        up,um=list(u),list(u)
        up[j]+=1
        um[j]-=1
        ans.append([(a-b)*Q(1,2) for a,b in zip(fun(up),fun(um))])
    return list(zip(*ans))
def fullgradient(p):
    rows=[]
    for t,s in zip(contact,signs):
        row=[0]*30
        for j,i in enumerate(t):
            a,b=p[t[(j+1)%3]]
            c,d=p[t[(j+2)%3]]
            row[2*i]=s*(b-d)
            row[2*i+1]=s*(c-a)
        rows.append(row[:21]+row[22:])
    for i in boundary:
        row=[0]*30
        row[2*i]=-2*p[i][0]
        row[2*i+1]=-2*p[i][1]
        rows.append(row[:21]+row[22:])
    return rows

def main():
    data=json.loads((ROOT/'proof15.json').read_text())
    m=10**80
    u=[Q(v,m) for v in data['centre']]
    r=Q(1,10**72)
    assert len(u)==16 and len(reps)==13 and len(rim)==3
    assert {image(t) for t in contact}==set(contact)
    assert {reflect[i] for i in boundary}==set(boundary)
    assert set(rim)|{reflect[i] for i in rim}==set(boundary)
    assert len(set(contact))==25 and all(t==tuple(sorted(t)) for t in contact)
    assert set(t for t,s in reps)|set(image(t) for t,s in reps)==set(contact)
    assert len(signs)==len(contact) and all(abs(s)==1 for s in signs)
    # Verify a contraction on the closed infinity-norm r-ball.
    W=[[Q(v,10**12) for v in row] for row in data['inverse']]
    assert len(W)==16 and all(len(row)==16 for row in W)
    assert max(sum(map(abs,row)) for row in W)<1000
    J=jac(u)
    f=fun(u)
    def dot(row,col):
        return sum(x*y for x,y in zip(row,col))
    assert max(abs(dot(row,f)) for row in W)<r/2
    assert max(sum(abs(int(i==j)-dot(row,col)) for j,col in enumerate(zip(*J)))
               for i,row in enumerate(W))<Q(1,4)
    assert Q(1,4)+1000*12*r < Q(1,2)
    assert Q(14,100)<u[15]-r<u[15]+r<Q(15,100)
    P=points(u)
    assert P[10][0]>r and P[10][1]==0
    assert all(abs(q)<1 for p in P for q in p)
    for i,p in enumerate(P):
        if i not in boundary: assert norm(p)+6*r<1
    triples=list(combinations(range(15),3))
    assert len(triples)==455
    for t in triples:
        if t in contact:
            assert signs[contact.index(t)]*det(P,t)>Q(13,100)
        else:
            assert abs(det(P,t))>u[15]+19*r
    # Dual inequalities at the exact root, with the root uncertainty added.
    # Work in the rotation gauge y_10=0, without any reflection restrictions.
    H=10**14
    U=[tuple(int(t*H) for t in p) for p in P]
    assert H*r<1
    rows=fullgradient(U)
    assert len(rows)==31 and all(len(row)==29 for row in rows)
    L=10**10
    weights=data['weights']
    assert len(weights)==58
    errmax=0
    for k,w in enumerate(weights):
        assert len(w)==31 and all(type(a)==int and a>=0 for a in w)
        assert sum(w)<316*L
        j=k//2
        sign=1 if k%2==0 else -1
        err=sum(abs(dot(w,col)-(sign*L*H if h==j else 0))
                for h,col in enumerate(zip(*rows)))+24*sum(w)
        assert 1000*err<L*H
        errmax=max(errmax,err)
    assert 316*1000 < 400*999
    assert Q(1,400)-Q(4,2048)>Q(1,2000)
    # A finite witness and a comparison with the earlier literal coordinates.
    sample=json.loads((ROOT/'points15.json').read_text())
    N=sample['denominator']
    Y=sample['numerators']
    assert N==10**64 and len(Y)==15
    assert all(len(p)==2 and all(type(v)==int for v in p) and norm(p)<=N*N for p in Y)
    assert Y==[[int(v*N) for v in p] for p in P]
    A=Q(min(abs(det(Y,t)) for t in triples),2*N*N)
    ref=Q(14007904425681719615898610362812776381103335527233650839081348089616953285122037,2*10**80)
    assert Q(5251,10**44)<A-ref<Q(5252,10**44)
    assert A<(u[15]-r)/2 and (u[15]+r)/2-A<Q(1,10**63)
    print('15-point exact root doubled area centre x 10^80',data['centre'][15])
    print('radius 10^-72, contraction verified')
    print('triples',len(triples),'active',len(contact),'boundary',len(boundary))
    print('dual vectors',len(weights),'upper residual x 10^10',errmax//H+1)
    print('rational doubled area numerator',min(abs(det(Y,t)) for t in triples),'denominator',N*N)
    print('increase over 40-decimal witness x 10^45',int(10**45*(A-ref)),'(floor)')
    print('OK')
if __name__=='__main__': main()

