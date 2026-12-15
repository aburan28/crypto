"""Exhaustive toy fixtures, pin and tensor-port checks."""
from itertools import product
from math import prod
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
from network import Curve
from verifier import Joint,code


def truth(sizes,flat,r):
    allowed=[]
    for i,n in enumerate(sizes):
        allowed.append([(j,e) for j in range(n) for e in ((1,-1) if i else (1,))])
    return {row for row in product(*allowed)
            if sum(e*(a+j*b) for (j,e),a,b in zip(row,flat[::2],flat[1::2]))%r==0}


def run(E,sizes,ports=False):
    r=E.r
    assert len({code(E,P) for P in E.points})==r
    total=mu=second=hits=extra=assignments=invalid=0
    N=prod(sizes)*2**(len(sizes)-1)
    for flat in product(range(r),repeat=2*len(sizes)):
        seeds=[(E.points[i],E.points[j]) for i,j in zip(flat[::2],flat[1::2])]
        net=Joint(E,seeds,sizes)
        oracle=truth(sizes,flat,r)
        expected=set()
        for a in range(1<<net.B):
            if net.valid(a) and net.decode(a) in oracle:
                expected.add(a)
        assert len(expected)==len(oracle)
        count=net.exact_count()
        assert count==len(expected)
        assert net.first()==min(expected,default=None)
        mu+=count
        second+=count*(count-1)
        hits+=bool(count)
        extra+=net.exact_count(drop_orientation=True)-count
        total+=1
        if not ports:
            continue
        for a in range(1<<net.B):
            # Raw Boolean contraction over all H witness bits, no histogram shortcut.
            zlist=[z for z in range(1<<net.width) if net.ports(a,z)]
            assert len(zlist)==int(a in expected)
            assignments+=1<<net.width
            invalid+=not net.valid(a)
        for pins in product((-1,0,1),repeat=net.B):
            mask=sum((z>=0)<<i for i,z in enumerate(pins))
            val=sum((z==1)<<i for i,z in enumerate(pins))
            assert net.exact_count(mask,val)==sum(a&mask==val for a in expected)
    assert mu*r==N*total and second*r*r==N*(N-1)*total
    print('p',E.p,'r',r,'sizes',sizes,'seeds',total,'hit',hits,'rows',mu,
          'extra x-only',extra,'port assignments',assignments,'padded addresses',invalid)
    return extra


def splits(E):
    seeds=[(E.points[1],E.points[2]),(E.points[4],E.points[3]),(None,E.points[1])]
    sizes=(4,2,2)
    oracle=truth(sizes,[1,2,4,3,0,1],E.r)
    net=Joint(E,seeds,sizes)
    assert all(0<len(set(range(s,s+k+(i>0)))&set(net.L.positions))<k+(i>0)
               for i,(s,k) in enumerate(net.layout))
    for m in range(1<<net.B):
        check=Joint(E,seeds,sizes,m)
        assert check.exact_count()==len(oracle)
        for a in range(1<<check.B):
            left=check.L.pack(a)
            right=check.R.pack(a)
            z=code(E,check.L.point(left))
            assert check.ports(a,z)==(check.decode(a) in oracle)
            for side,x in ((check.L,left),(check.R,right)):
                for q in range(1<<check.width):
                    assert side.predicate(x,q)==all(side.predicate(x,(q>>lo)%(1<<min(2,check.width-lo)),lo,min(2,check.width-lo))
                                                    for lo in range(0,check.width,2))
    print('balanced split',net.L.positions,net.R.positions,'all cuts checked',1<<net.B)


if __name__=='__main__':
    E=Curve(7,1,1,5)
    assert run(E,(2,2),True)>0
    assert run(E,(3,2),True)>0
    run(E,(2,2,2))
    run(E,(1,1,1))
    run(Curve(5,2,1,7),(4,3))
    splits(E)
