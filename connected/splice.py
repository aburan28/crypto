"""Empirical lower bounds on wires for every balanced cut, using output diversity."""
from collections import Counter, defaultdict
from random import Random
from cuts import masks,partial
from rolling import Curve,code


def diversity(words,address,output):
    buckets=defaultdict(set)
    for z,word in enumerate(words):
        buckets[z&~address].add(word&output)
    return max(map(len,buckets.values()))


def exact_cut_scan(E,B,vectors):
    H=E.bits+1
    maskZ=(1<<B)-1
    maskY=(1<<H)-1
    k=B//3
    score=Counter()
    cases=0
    for W in vectors:
        words=[code(E,E.points[x]) for x in partial(W,E.r)]
        # By symmetry put address bit zero on the left.
        best=B+1
        for size in range(k,B-k+1):
            for I in masks(B,size):
                if not I&1:
                    continue
                for F in range(1<<H):
                    messages=max(diversity(words,I,F),diversity(words,maskZ^I,maskY^F))
                    best=min(best,(messages-1).bit_length())
                    cases+=1
        score[best]+=1
    assert score[0]>=1
    print('all balanced cuts B',B,'r',E.r,'cuts',cases,'min lower bound incl zero control',sorted(score.items()))


if __name__=='__main__':
    E=Curve(19,2,9,23)
    rng=Random(9011)
    exact_cut_scan(E,6,[(0,)*6]+[tuple(rng.randrange(23) for _ in range(6)) for _ in range(16)])
