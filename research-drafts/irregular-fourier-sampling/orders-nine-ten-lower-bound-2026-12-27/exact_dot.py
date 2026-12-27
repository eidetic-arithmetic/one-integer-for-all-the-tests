import numpy as np


Base=2**20


def chunks(M):
    magnitude=abs(M)
    positive=M>=0
    lo=magnitude%Base
    hi=magnitude//Base
    return np.where(positive,lo,-lo),np.where(positive,hi,-hi)


def envelope_matrix(M):
    size,count=M.shape
    result=np.empty((2*count,size),dtype=np.float64)
    np.maximum(M.T,0,out=result[:count])
    np.minimum(M.T,0,out=result[count:])
    return result


class ExactEnvelope:
    def __init__(self,other):
        lo,hi=chunks(other)
        self.rows=len(other)
        self.parts=[envelope_matrix(part) for part in (lo,hi,lo+hi)]
        self.sizes=[int(abs(M).max()) for M in self.parts]

    def apply(self,envelope):
        lo,hi=chunks(envelope)
        exact=[]
        for M,rows,bound in zip(self.parts,(lo,hi,lo+hi),self.sizes):
            assert rows.shape[1]*int(abs(rows).max())*bound<2**53
            exact.append((rows.astype(np.float64)@M).astype(np.int64))
        a,b,c=exact
        return a+Base*(c-a-b)+Base*Base*b


def envelope_minima(low,high,other,threshold):
    # A group below the threshold will be subdivided. Its first failing
    # bound suffices and the rest of its opposite labels may be skipped.
    lower=np.full(len(low),2**62,dtype=np.int64)
    witnesses=np.full(len(low),-1,dtype=np.int64)
    size=49152
    for begin in range(0,len(other),size):
        live=np.flatnonzero(lower>threshold)
        if not len(live):
            break
        block=ExactEnvelope(other[begin:begin+size])
        for i in range(0,len(live),48):
            ids=live[i:i+48]
            values=block.apply(np.column_stack((low[ids],high[ids])))
            index=values.argmin(1)
            bounds=values[np.arange(len(ids)),index]
            indices=ids[bounds<lower[ids]]
            witnesses[indices]=index[bounds<lower[ids]]+begin
            lower[indices]=bounds[bounds<lower[ids]]
    return lower,witnesses
