"""Independent local tensor contractions for G7 on the small order-five fixture.

Sum the output-bit tensors at fixed interface bits, then sum addresses.
No reference to the functional witness construction in this calculation.
"""
from itertools import product
from functools import lru_cache
from network import Curve

E=Curve(7,1,1,5)
W=1<<E.H
O=E.code(None)


@lru_cache(None)
def links(i,u,v,word,slice_width):
    # Eliminate equality stars. With the interface fixed each copy has
    # exactly one legal assignment, including in the last partial slice.
    sign=-1 if i and word>=4 else 1
    j=word%4 if i else word
    if j>=(3 if i else 2):
        return ()
    target=E.enc[(sign*(u+j*v))%5]
    outputs=[]
    for z in range(W):
        if all(((target^z)>>lo)&((1<<slice_width)-1)==0
               for lo in range(0,E.H,slice_width)):
            outputs.append(z)
    return tuple(outputs)


@lru_cache(None)
def plus_output(a,b,corrupt):
    # Matrix element after summing all internal output words against the O pin.
    return sum(int(E.add_gate(a,b,x) or (corrupt and (a,b,x)==(O,E.enc[1],O)))
               for x in range(W) if x==O)


def sliced(u,v,a,b,left,right,w,corrupt=False):
    return sum(plus_output(x,y,corrupt) for x in links(0,u,v,left,w)
               for y in links(1,a,b,right,w))


@lru_cache(None)
def pair(a,b):
    return tuple(y for y in range(W) if E.add_gate(a,b,y))


def expanded(u,v,a,b,left,right):
    if right%4>=3:
        return 0
    sign=-1 if right>=4 else 1
    # For fixed bits each constant-bit predicate contracts against its unique word.
    parts=[u,left*v,sign*a,sign*(right&1)*b,sign*((right>>1)&1)*2*b]
    cur={E.enc[parts[0]]:1}
    for point in parts[1:]:
        new={}
        for x,count in cur.items():
            for out in pair(x,E.enc[point%5]):
                new[out]=new.get(out,0)+count
        cur=new
    return cur.get(O,0)


if __name__=='__main__':
    rejected=total=survive=0
    for u,v,a,b in product(range(5),repeat=4):
        for left,right in product(range(2),range(8)):
            correct=expanded(u,v,a,b,left,right)
            assert 0<=correct<=1
            for w in (1,2,3,7):
                assert sliced(u,v,a,b,left,right,w)==correct
            rejected+=sliced(u,v,a,b,left,right,3,True)!=correct
            survive+=correct
            total+=1
    assert rejected and survive==1500
    print('addressed tensor counts',total,'satisfying',survive,'detected extra-root errors',rejected)
