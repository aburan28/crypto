"""Hasse projection using coefficients of reciprocal series and the shift test."""
from collections import Counter
from itertools import product,combinations
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'g34'))
from product34 import fixture,Curve


def projector(E):
    p=E.p
    q=next(x for x in range(p) if all(P is None or P[0]!=x for P in E.points))
    # Solve (q-x+t) f=1 by repeated ordinary coefficient extraction.
    series={None:[0]*(p-1)}
    for P in E.points[1:]:
        t=pow(q-P[0],-1,p)
        z=[t]
        for _ in range(1,p-1):
            z.append(-z[-1]*t%p)
        assert z[-1]==p-1
        series[P]=z
    cases=wrong=hits=0
    for A,B in product(product(E.points,repeat=2),repeat=2):
        for u in E.points:
            terms=[]
            for i,x in enumerate(A):
                for j,y in enumerate(B):
                    v=E.plus(E.plus(u,E.neg(x)),E.neg(y))
                    terms.append((v,1,2*i+j))
            cases+=1
            for k in (1,2):
                ref=sum(t[k] for t in terms if t[0] is None)%p
                z=[sum(t[k]*series[t[0]][i] for t in terms)%p for i in range(p-1)]
                total=sum(t[k] for t in terms)
                assert (total+z[-1])%p==ref
                wrong+=(total+z[-2])%p!=ref
                hits+=ref!=0
    print('p r q cases nonzero_components wrong_adjacent',p,E.r,q,cases,hits,wrong)
    assert wrong


def translates():
    E=fixture(101,a=53)
    p=E.p
    slot=E.points[:6]
    rest=[Y for Y in E.points if all(E.plus(Y,v) is not None for v in slot)]
    labels=[i*i for i in range(len(slot))]
    assert len(set(labels))==len(labels)
    highest=pairmax=records=tests=0
    for co in product(range(-1,2),repeat=6):
        if not any(co):
            continue
        records+=1
        D=3 if co[2] or co[5] else 2 if co[1] or co[4] else 0
        def f(P):
            x,y=P
            return tuple((z+x*b+y*c)%p for z,b,c in (co[:3],co[3:]))
        overlap=Counter()
        totals=pairs=0
        for Y in rest:
            data=[f(E.plus(Y,v)) for v in slot]
            wanted=[(-a*pow(b,-1,p)-c)%p if b else (-1 if a else None)
                    for (a,b),c in zip(data,labels)]
            # Adversarial common digit for the rest, maximizing the zeros.
            choices=Counter(z for z in wanted if z is not None and z>=0)
            chosen=choices.most_common(1)[0][0] if choices else 0
            ids=[i for i,z in enumerate(wanted) if z is None or z==chosen]
            totals+=len(ids)
            pairs+=len(ids)*(len(ids)-1)//2
            for i,j in combinations(ids,2):
                a,b=data[i]
                c,d=data[j]
                assert (c*b-a*d+(labels[j]-labels[i])*b*d)%p==0
                overlap[i,j]+=1
                tests+=1
        bound=(2 if any(co[3:]) else 1)*D
        assert all(x<=bound for x in overlap.values())
        assert totals*(totals-len(rest))<=2*pairs*len(rest)
        assert 2*pairs<=bound*len(slot)*(len(slot)-1)
        pairmax=max([pairmax,*overlap.values()])
        highest=max(highest,totals)
    print('shift p a c r slots rest settings paired_zeros max_pair max_total',
          E.p,E.a,E.c,E.r,len(slot),len(rest),records,tests,pairmax,highest)


if __name__=='__main__':
    projector(Curve(5,2,1,7))
    projector(Curve(7,2,1,5))
    translates()
