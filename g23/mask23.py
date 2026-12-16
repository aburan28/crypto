"""Independent exhaustive two-layer incidence, masked anchors and partition bias."""
from collections import Counter
from itertools import permutations, product
from flow23 import rank


def experiment(mixed):
    r = 7
    tags = (1,2) if mixed else (1,2,3)
    weights = [(1,2,3),(1,2,4)] if mixed else [(1,2,3)]
    layouts = [(0,1,2,3,4,5,0),(0,1,2,3,4,1,5)]
    q=len(tags)
    rows=[]
    for v,w in product(permutations(range(r),3),weights):
        t = sum(i*j for i,j in zip(v,w))%r
        if t not in tags:
            continue
        a=[0]*r
        for i,j in zip(v,w):
            a[i]=j
        rows.append((v,tuple(a),tags.index(t),w==weights[0]))
    assert len(rows)==len({row for v,row,i,a in rows})
    cuts = [tuple(i for i,(v,_,_,_) in enumerate(rows) if len({colors[x] for x in v})==3)
            for colors in layouts]

    def dims(I):
        a=[rows[i][1] for i in I]
        h=[rows[i][1]+tuple(int(j==rows[i][2]) for j in range(q)) for i in I]
        l=rank(a,r)
        return l,rank(h,r)-l

    # This direct sufficient certificate for a layer uses only its
    # outside-bucket rows and one possible base representation of y.
    # If it already fixes y in ker M, every extension fixes y as well.
    def layer(side,A):
        eligible=set(cuts[side])
        colors=layouts[side]
        def contained(v,S):
            return all(S>>x&1 for x in v)
        I={i for i in eligible if contained(rows[i][0],A)}
        good=0
        for y in range(r):
            mask=A & sum(1<<x for x in range(r) if colors[x]!=colors[y])
            J={i for i in eligible if contained(rows[i][0],mask)}
            unit=tuple(int(i==y) for i in range(r))
            for i in sorted(eligible):
                v,a,t,base=rows[i]
                if not(base and t==0 and v[0]==y and contained(v[1:],mask)):
                    continue
                M=[rows[j][1] for j in J]+[a]
                if rank(M,r)==rank(M+[unit],r):
                    good |= 1<<y
                    break
        return I,good

    data=[[layer(s,A) for A in range(1<<r)] for s in range(2)]
    for s,A,y in product(range(2),range(1<<r),range(r)):
        delete=sum(1<<x for x in range(r) if layouts[s][x]==layouts[s][y])
        assert (data[s][A][1]^data[s][A&~delete][1])>>y&1==0
    counts=Counter()
    cache={}
    def dimensions(I):
        key=frozenset(I)
        if key not in cache:
            cache[key]=dims(key)
        return cache[key]

    for A,B in product(range(1<<r),repeat=2):
        counts['pairs']+=1
        U=A|B
        I,g0=data[0][A]
        J,g1=data[1][B]
        n=U.bit_count()
        lower=dimensions(I|J)
        assert lower[1]<=1
        allgood=(g0|g1)==(1<<r)-1
        if not allgood:
            continue
        counts['allgood']+=1
        # Enumerate layer assignments literally, keeping one column per point.
        R=set()
        for i,(v,_,_,_) in enumerate(rows):
            for assignment in product(range(2),repeat=3):
                if all((A,B)[s]>>x&1 for s,x in zip(assignment,v)) and len({
                        (s,layouts[s][x]) for s,x in zip(assignment,v)})==3:
                    R.add(i)
                    break
        assert I|J<=R
        assert dimensions(R)[0]==n
        counts['extra_rank']+=int(lower[0]<n)
        counts['projects']+=dimensions(R)[1]
        counts['no_single_layer']+=int(max(g0,g1)<(1<<r)-1)
    print('mixed' if mixed else 'fixed',sorted(counts.items()))
    assert counts['allgood']>0 and counts['no_single_layer']>0


def adverse():
    # For the equal triple, force u1=T=1. The other entries are negatives.
    # A balanced coloring can remove all these masked anchors.
    r=101
    K=51
    codes={0:K-1}
    for i in range(1,K):
        codes[i]=i-1
        codes[r-i]=i-1+K
    assert len(set(codes.values()))==r
    def surviving(a,b):
        colors=[((a*codes[i]+b)%r)%K for i in range(r)]
        return sum(len({colors[1],colors[u],colors[-u%r]})==3 for u in range(r))
    assert surviving(1,0)==0
    hist=Counter(surviving(a,b) for a in range(1,r) for b in range(r))
    assert sum(hist.values())==r*(r-1)
    print('paired residual legal masked representations after prehash',sorted(hist.items()))


if __name__=='__main__':
    adverse()
    experiment(True)
    experiment(False)
