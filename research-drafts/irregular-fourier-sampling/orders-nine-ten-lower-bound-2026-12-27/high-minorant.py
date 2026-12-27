from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial, lcm, perm, prod
from pathlib import Path
from sys import argv, path

import numpy as np
from flint import fmpz_mat

here=Path(__file__).resolve().parent
path[:0]=[str(here.parent.parent),str(here.parent)]
from cosine_moments import character, partitions, z
from ten_slots import lift
from seven_bounds import bernstein
from exact_dot import envelope_minima

Degree=14
Half=Degree//2
Fixed=4_000_000
Base=2**30
Den=10**13
ShapeScale=13
P=(9983956185975,-842297342432637,11747543440770664,-64167850485707888,
   177605435456736000,-269772049664794720,215143111911759744,-70294752369486424)


def verify_minorant():
    for k in range(Half+1):
        assert sum(comb(j,k)*P[j] for j in range(k,Half+1)) < (-Den if k==0 else 0)
    order=35
    p=[Q((-1)**j,factorial(2*j)) for j in range(order+1)]
    for j in range(Half+1):
        p[j]-=Q(P[j],Den*ShapeScale**(2*j))
    for i in range(ShapeScale**2):
        local=[sum(p[j]*comb(j,k)*i**(j-k) for j in range(k,order+1)) for k in range(order+1)]
        assert min(bernstein(order,local))>0


def tables(n):
    labels=np.array([(0,*y,Degree) for y in combinations_with_replacement(range(Degree+1),n-2)
                     if 2*sum(y)<=Degree*(n-2)],dtype=np.int64)
    powers=np.array([[sum((-1)**(r-j)*comb(i,j)*comb(Degree-i,r-j) for j in range(r+1))
                      for r in range(Degree+1)] for i in range(Degree+1)],dtype=np.int64)
    all_parts=[p for d in range(Degree+1) for p in partitions(d,Degree) if len(p)<=n]
    limit=max(perm(n,len(p))*prod(comb(Degree,r) for r in p) for p in all_parts)
    multiplier=Degree*max(comb(Degree,j) for j in range(Degree+1))
    assert limit//Base+2*multiplier*Degree<2**62
    assert Base*(1+multiplier*Degree)<2**62
    out={(): (np.zeros(len(labels),dtype=np.int64),np.ones(len(labels),dtype=np.int64))}
    for j in range(n):
        b=powers[labels[:,j]].T.copy()
        for p in reversed(all_parts[1:]):
            if len(p)>j+1:
                continue
            hi,lo=out.get(p,(0,0))
            for r,multiplicity in Counter(p).items():
                index=p.index(r)
                hp,lp=out[p[:index]+p[index+1:]]
                coefficient=multiplicity*b[r]
                hi=hi+coefficient*hp
                lo=lo+coefficient*lp
            out[p]=(hi+lo//Base,lo%Base)
    return labels,out


def transformations(d,n,raw):
    parts=[p for p in partitions(d,Degree) if 1 not in p]
    weight=[perm(n,len(p))*prod(comb(Degree,r) for r in p) for p in raw]
    den=lcm(*weight)
    rows=[lift(n,p) for p in parts]
    A=fmpz_mat([[row[u]*(den//w) for u,w in zip(raw,weight)] for row in rows]).transpose()
    diagrams=[(p,prod(n+j-i for i,m in enumerate(p) for j in range(m)))
              for p in partitions(d,Degree) if len(p)<=n]
    common=lcm(*(t for _,t in diagrams))
    M=fmpz_mat(len(parts),len(parts))
    factor=factorial(Degree)
    for shape,t in diagrams:
        v=[character(shape,p)*(factor//z(p))*n**len(p) for p in parts]
        for i,a in enumerate(v):
            if a:
                for j,b in enumerate(v):
                    if b:
                        M[i,j]+=a*b*(common//t)
    common*=factor**2
    M*=factorial(d)
    return A*Fixed,den*n**d,A*M*Fixed,den*n**d*common


def vectors(n,top,out):
    left=[]
    right=[[] for _ in range(Half+1)]
    for d in range(0,Degree+1,2):
        raw=[p for p in partitions(d,Degree) if len(p)<=n]
        X,xd,Y,yd=transformations(d,n,raw)
        degree=d//2
        W=[]
        for sp in range(Half+1):
            aperture=sum(Q(comb(degree,k)*comb(sp,k),comb(Half,k))*81**(degree-k)*(top*top-81)**k
                         for k in range(min(sp,degree)+1))
            W.append(aperture*Q(P[degree],Den*(4*ShapeScale)**d))
        a=[]
        b=[[] for _ in W]
        for i in range(0,len(out[()][0]),3000):
            hi=np.column_stack([out[p][0][i:i+3000] for p in raw]).tolist()
            lo=np.column_stack([out[p][1][i:i+3000] for p in raw]).tolist()
            block=fmpz_mat([[x*Base+y for x,y in zip(row,s)] for row,s in zip(hi,lo)])
            exact_x=(block*X).entries()
            exact_y=(block*Y).entries()
            a.append(np.array([int(z//xd) for z in exact_x],dtype=np.int64).reshape(-1,X.ncols()))
            for batch,w in zip(b,W):
                batch.append(np.array([int(z*w.numerator//(yd*w.denominator)) for z in exact_y],dtype=np.int64)
                             .reshape(-1,Y.ncols()))
        left.append(np.vstack(a))
        for output,batch in zip(right,b):
            output.append(np.vstack(batch))
        print('degree',n,d,flush=True)
    return np.column_stack(left),np.vstack([np.column_stack(t) for t in right])


def prove_band(n,top):
    labels,data=tables(n)
    print('labels',n,len(labels),flush=True)
    u,v=vectors(n,top,data)
    del data
    assert u.min()>-2**63 and v.min()>-2**63
    umax=np.max(abs(u),axis=0)
    vmax=np.max(abs(v),axis=0)
    loss=sum(map(int,umax))+sum(map(int,vmax))+len(umax)
    assert sum(int(a)*int(b) for a,b in zip(umax,vmax))<2**62
    print('loss',n,float(Q(loss,Fixed**2)),flush=True)
    # Each subdivision compares its feature bounding box against the full opposite list.
    waiting=[np.arange(len(u))]
    smallest=Fixed**2
    leaves=0
    while waiting:
        following=[]
        low=np.stack([u[g].min(0) for g in waiting])
        high=np.stack([u[g].max(0) for g in waiting])
        bounds,witnesses=envelope_minima(low,high,v,loss)
        for g,a,b,value,l in zip(waiting,low,high,bounds,witnesses):
            value=int(value)
            if value>loss:
                leaves+=1
                smallest=min(smallest,value-loss)
            elif len(g)==1:
                print('unresolved',labels[g[0]],labels[l%len(u)],l//len(u),float(Q(value-loss,Fixed**2)),flush=True)
                return False
            else:
                axis=max(range(len(a)),key=lambda j:int(b[j]-a[j])*int(vmax[j]))
                mask=u[g,axis]<=(a[axis]+b[axis])//2
                assert mask.any() and not mask.all()
                following.extend((g[mask],g[~mask]))
        waiting=following
        print('live groups',n,len(waiting),'leaves',leaves,flush=True)
    print('accepted',n,top,leaves,smallest,'/',Fixed**2,flush=True)
    return True


if __name__=='__main__':
    verify_minorant()
    top=Q(argv[1]) if len(argv)>1 else Q(11)
    for n in map(int,argv[2:] or ('9','10')):
        assert prove_band(n,top)
