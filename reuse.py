"""Optimize a stated full-signed-list proxy with arbitrary positive block sizes."""
from math import prod
from itertools import combinations, product
from fractions import Fraction as F
from counts import rows


def cost(r,L,R,s):
    g=4*r.bit_length()
    # inverse of the union upper bound for usable success, iid labels
    return (g*(s+1)+L+R)*max(F(1),F(2*r*r,L*R*(r-1)))


def optimize(r):
    # Two or more blocks on each side. Dominated tuples with same list
    # length and higher generation cost cannot minimize the objective.
    best=cost(r,4,4,4)
    a=1
    while (2*a)**4 < 2*r:
        a+=1
    best=min(best,cost(r,(2*a)**2,(2*a)**2,4*a))
    cap=int(best)
    table={}
    def extend(sizes,L,small):
        if len(sizes)>=2:
            if L not in table or sum(sizes)<sum(table[L]):
                table[L]=sizes
        for b in range(small,cap//(2*L)+1):
            if L*2*b+4*r.bit_length()*(sum(sizes)+b+3)>cap:
                break
            extend(sizes+(b,),L*2*b,b)
    extend((),1,1)
    winner=None
    for L in sorted(table):
        for R in sorted(table):
            if R<L:
                continue
            if L+R>best:
                break
            left,right=table[L],table[R]
            z=cost(r,L,R,sum(left)+sum(right))
            if z<=best:
                best=z
                winner=(left,right)
    assert winner
    return best,winner


def partitions(s):
    # Each partition of six positions gives four nonempty blocks 2,1 | 2,1.
    for a in combinations(range(s),2):
        for b in sorted(set(range(s))-set(a)):
            rest=sorted(set(range(s))-set(a)-{b})
            for c in combinations(rest,2):
                yield a,(b,),c,tuple(sorted(set(rest)-set(c)))


def vectors(side,s):
    for i,j in product(*side):
        for sign in (-1,1):
            yield tuple((t==i)+sign*(t==j) for t in range(s))


def check_reuse():
    s=6
    left,right,W=set(),set(),set()
    for step,parts in enumerate(partitions(s),1):
        L,R=(set(vectors(side,s)) for side in (parts[:2],parts[2:]))
        left.update(L)
        right.update(R)
        for a,b,sig in product(L,R,(-1,1)):
            row=tuple(x+sig*y for x,y in zip(a,b))
            if next(v for v in row if v)<0:
                row=tuple(-v for v in row)
            W.add(row)
        assert len(W)<=min(step*32,2*len(left)*len(right))
        if step in (1,2,10,30,60,180):
            print('prefix',step,'raw rows',step*32,'distinct',len(W),'half records',len(left),len(right))
    assert W==set(map(tuple,rows((1,1,2,2),False)))
    for r in (3,5):
        hist={}
        for x in product(range(r),repeat=s):
            z=sum(sum(i*j for i,j in zip(x,w))%r==0 for w in W)
            hist[z]=hist.get(z,0)+1
        assert sum(k*v for k,v in hist.items())==len(W)*r**(s-1)
        assert sum(k*(k-1)*v for k,v in hist.items())==len(W)*(len(W)-1)*r**(s-2)
        print('unrestricted union',r,'point hit',1-F(hist.get(0,0),r**s))


if __name__=='__main__':
    check_reuse()
    for r in (101,1009,10007,65537,262147,1048573):
        z,(left,right)=optimize(r)
        print('proxy',r,'min',str(z),'left',left,'right',right,'/ sqrt',round(float(z)/r**.5,4))
