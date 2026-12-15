"""Exact optimization of the common-slice design under an explicit cost model."""
from math import log2


def ceildiv(a,b):
    return (a+b-1)//b


def degree_price(d):
    a=d**10
    lo,hi=0,d*d
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**9<a:
            lo=mid
        else:
            hi=mid
    return hi


def score(b,B,m,v,J):
    H=2*b+1
    c=ceildiv(H,v)
    E=m*H+B*(c+1)+(m-1)*J
    D=max(ceildiv(B,m)+v,c+1)
    return max(E,degree_price(D)),E,D,m,v


def optimize(b,B,J):
    H=2*b+1
    best=score(b,B,2,b,J)
    for m in range(2,B+1):
        if m*H+2*B+(m-1)*J>best[0]:
            break
        # Only smallest width giving each distinct ceiling can help.
        v=1
        while v<=H:
            best=min(best,score(b,B,m,v,J))
            c=ceildiv(H,v)
            if c==1:
                break
            v=ceildiv(H,c-1)
    return best


if __name__=='__main__':
    for b in (16,64,128,256,512,1024,4096,65536,1048576):
        for j in (1,32):
            A,E,D,m,v=optimize(b,b,(2*b+1)*j)
            assert A**9>=D**10
            print('b',b,'J/H',j,'padded',A,'edges',E,'D_front',D,'blocks',m,
                  'slice',v,'s/(b sqrt(log s))',round(A/(b*log2(A)**.5),4))
