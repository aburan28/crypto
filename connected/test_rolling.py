from itertools import product, permutations
from collections import Counter
from random import Random
from rolling import Rolling,Joint,Curve,normalized,width
from test_joint import truth
from verifier import Folded


def tiny(E,sizes,all_orders):
    r=E.r
    cases=solns=front=wild=tensor=0
    for f in product(range(r),repeat=2*len(sizes)):
        seeds=[(E.points[u],E.points[v]) for u,v in zip(f[::2],f[1::2])]
        net=Joint(E,seeds,sizes)
        rows=truth(sizes,f,r)
        for order in (permutations(range(net.B)) if all_orders else [tuple(range(net.B))]):
            g=Rolling(net,order)
            vals=g.addresses()
            assert {net.decode(z) for z in vals}==rows and g.count()==len(rows)
            assert g.probes+2<=2**(net.B//2)+2**(net.B-net.B//2)
            solns+=len(vals)
            front+=g.probes
            cases+=1
            if all_orders:
                for digits in product((-1,0,1),repeat=net.B):
                    mask=sum((d!=-1)<<i for i,d in enumerate(digits))
                    pin=sum((d==1)<<i for i,d in enumerate(digits))
                    assert g.count(mask,pin)==sum((z&mask)==pin for z in vals)
                    wild+=1
                # Sum over every internal bit assignment, including unused labels.
                for z in range(1<<net.B):
                    multiplicity=0
                    for states in product(*(range(1<<w) for w in g.widths)):
                        multiplicity+=all(g.vertex(i,states[i],z>>j&1,states[i+1])
                                          for i,j in enumerate(order))
                        tensor+=1
                    assert multiplicity==int(z in vals)
    print('tiny',r,sizes,'layouts',cases,'rows',solns,'build probes',front,'pins',wild,'port assignments',tensor)


def panel(params,B,seed,trials):
    E=Curve(*params)
    rng=Random(seed)
    # All singleton or binary indices. The signed choices are independent after normalization.
    sizes=(2 if B%2 else 1,)+(2,)*(B//2)
    histogram=Counter()
    bill=baseline=peak=queries=0
    hits=0
    for t in range(trials):
        f=[rng.randrange(E.r) for _ in range(2*len(sizes))]
        net=Joint(E,[(E.points[i],E.points[j]) for i,j in zip(f[::2],f[1::2])],sizes)
        order=list(range(B))
        rng.shuffle(order)
        g=Rolling(net,order)
        assert net.B==B and net.exact_count()==g.count()
        hits+=g.count()>0
        histogram[g.degree]+=1
        bill+=g.probes
        queries+=g.trim
        peak=max(peak,max(g.sizes))
        baseline+=(1<<(B//2))+(1<<(B-B//2))-2
    print('panel p',E.p,'r',E.r,'B',B,'trials',trials,'hits',hits,
          'peak live',peak,'degrees',sorted(histogram.items()),'frontier additions',bill,
          'unduplicated budget',baseline,'trim additions',queries)


if __name__=='__main__':
    tiny(Curve(7,1,1,5),(2,2),True)
    tiny(Curve(5,2,1,7),(4,2),False)
    tiny(Curve(7,1,1,5),(2,2,2),False)
    for params in [(1279,3,8,1291),(2017,3,2,2027)]:
        panel(params,params[-1].bit_length(),2091,256)
