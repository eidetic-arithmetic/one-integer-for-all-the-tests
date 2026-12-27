from collections import Counter
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb, factorial
from pathlib import Path
from sys import argv, path

import numpy as np
from flint import fmpz_mat

here=Path(__file__).resolve().parent
repo=next(p for p in (here,here.parent,here.parent.parent)
          if (p/'cosine_moments.py').is_file())
path.insert(0,str(repo))
from cosine_moments import COEFF, partitions
import ten_slots

path.insert(0,str(here.parent))
from seven_bounds import bernstein

SCALE=4_000_000
ten_slots.SCALE=SCALE
S=9
Polynomials={
    Q(10):(9892231233845,-396750816274482,2537153473156154,-5901538770694840,5855132097359269,-2123610377621471),
    Q(103,10):(9856676073833,-394611323565985,2499748724387750,-5713728371315312,5512848481817084,-1926589113668092),
    Q(52,5):(9842240413329,-393785093378603,2486069835273132,-5648322225571588,5399330078323236,-1864207197335044),
}


def verify_minorant():
    den=10**13
    for k in range(6):
        assert sum(comb(j,k)*P[j] for j in range(k,6)) < (-den if k==0 else 0)
    poly=[Q((-1)**j,factorial(2*j)) for j in range(26)]
    for j in range(6):
        poly[j]-=Q(P[j],den*S**(2*j))
    for k in range(S*S*2):
        lo=Q(k,2)
        local=[sum(poly[j]*comb(j,i)*lo**(j-i)*Q(1,2)**i for j in range(i,26))
               for i in range(26)]
        assert min(bernstein(25,local))>0


def tables(n):
    labels=np.array([(0,*v,10) for v in combinations_with_replacement(range(11),n-2)
                     if sum(v)<=5*(n-2)],dtype=np.int64)
    powers=np.array([[sum((-1)**(r-j)*comb(i,j)*comb(10-i,r-j) for j in range(r+1))
                      for r in range(11)] for i in range(11)],dtype=np.int64)
    all_parts=[p for d in range(11) for p in partitions(d) if len(p)<=n]
    out={():np.ones(len(labels),dtype=np.int64)}
    for j in range(n):
        b=powers[labels[:,j]].T.copy()
        for p in reversed(all_parts[1:]):
            if len(p)>j+1:
                continue
            column=out.get(p,0)
            for r,multiplicity in Counter(p).items():
                i=p.index(r)
                column=column+multiplicity*b[r]*out[p[:i]+p[i+1:]]
            out[p]=column
    return labels,out


def rescale(q,t,degree):
    return sum(Q(comb(degree,k)*comb(t,k),comb(5,k))*81**(degree-k)*(q*q-81)**k
               for k in range(min(t,degree)+1))


def vectors(n,out,top):
    features=[]
    products=[[] for _ in range(6)]
    for d in range(0,11,2):
        raw=[p for p in partitions(d) if len(p)<=n]
        data=np.column_stack([out[p] for p in raw])
        (X,xd),(Y,yd)=ten_slots.numerators(d,n,raw)
        degree=d//2
        weights=[Q(10*P[degree],COEFF[degree]*(9*S)**d)*rescale(top,l,degree)
                 for l in range(6)]
        first=[]
        second=[[] for _ in range(6)]
        for i in range(0,len(data),6000):
            block=fmpz_mat(data[i:i+6000].tolist())
            F=(block*X).entries()
            G=(block*Y).entries()
            first.append(np.array([int(v//xd) for v in F],dtype=np.int64).reshape(-1,X.ncols()))
            for target,w in zip(second,weights):
                target.append(np.array([int((v*w.numerator)//(yd*w.denominator)) for v in G],dtype=np.int64)
                              .reshape(-1,Y.ncols()))
        features.append(np.vstack(first))
        for target,batch in zip(products,second):
            target.append(np.vstack(batch))
    return np.column_stack(features),np.vstack([np.column_stack(t) for t in products])


def check(n,top):
    labels,data=tables(n)
    x,y=vectors(n,data,top)
    assert x.min()>-2**63 and y.min()>-2**63
    xmax=np.max(abs(x),axis=0)
    ymax=np.max(abs(y),axis=0)
    loss=sum(map(int,xmax))+sum(map(int,ymax))+len(xmax)
    assert sum(int(a)*int(b) for a,b in zip(xmax,ymax)) < 2**62
    waiting=[np.arange(len(x))]
    pos=np.maximum(0,y).T.copy()
    neg=np.minimum(0,y).T.copy()
    print(n,len(x),float(Q(loss,SCALE*SCALE)),flush=True)
    leaves=0
    margin=SCALE**2
    while waiting:
        following=[]
        for i in range(0,len(waiting),16):
            batch=waiting[i:i+16]
            low=np.stack([x[g].min(0) for g in batch])
            high=np.stack([x[g].max(0) for g in batch])
            bounds=(low@pos+high@neg).min(1)
            for g,a,b,value in zip(batch,low,high,bounds):
                if int(value)>loss:
                    leaves+=1
                    margin=min(margin,int(value)-loss)
                    continue
                if len(g)==1:
                    index=(a@pos+b@neg).argmin()
                    print('unresolved',labels[g[0]],labels[index%len(x)],index//len(x),
                          float(Q(int(value)-loss,SCALE*SCALE)),flush=True)
                    return False
                j=max(range(len(a)),key=lambda t: int(b[t]-a[t])*int(ymax[t]))
                mask=x[g,j]<=(a[j]+b[j])//2
                assert mask.any() and not mask.all()
                following.extend((g[mask],g[~mask]))
        waiting=following
    print('accepted',n,top,leaves,margin,'/',SCALE**2,flush=True)
    return True


if __name__=='__main__':
    top=Q(argv[1]) if len(argv)>1 else Q(10)
    P=Polynomials[top]
    verify_minorant()
    for n in (9,10):
        assert check(n,top)
