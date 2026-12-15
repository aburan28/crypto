"""Sign recovery, independence of partitions, affine and holdout checks."""
from itertools import product
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
from network import Curve
from verifier import Joint,Folded
from test_joint import truth


def audit(E,sizes,vectors,masks):
    tests=recovered=flips=double=folded=0
    for f in vectors:
        oracle=truth(sizes,f,E.r)
        seeds=[(E.points[i],E.points[j]) for i,j in zip(f[::2],f[1::2])]
        for m in masks:
            net=Joint(E,seeds,sizes,m)
            check=Folded(net)
            result=[]
            for x,y in check.witnesses():
                assert check.tag(check.left,x)==check.tag(check.right,y)
                addresses=check.recover(x,y)
                assert len(addresses)==1+(check.right.point(y) is None)
                folded+=1
                flips+=int(check.left.point(x)!=check.right.point(y))
                double+=len(addresses)==2
                result.extend(net.decode(a) for a in addresses)
            assert len(result)==len(oracle) and set(result)==oracle
            assert len(result)==net.exact_count()
            recovered+=len(result)
            tests+=1
    assert recovered==folded+double
    print('p',E.p,'sizes',sizes,'cases',tests,'folded hits',folded,
          'sign flips',flips,'infinity doubles',double,'rows',recovered)
    return flips,double


def folded_ports(E):
    count=accepted=0
    for vec in product(E.points,repeat=4):
        check=Folded(Joint(E,[vec[:2],vec[2:]],(2,2)))
        expected=set(check.witnesses())
        for x,y in product(range(4),range(1)):
            true_words=[z for z in range(1<<check.width) if check.ports(x,y,z)]
            assert len(true_words)==int((x,y) in expected)
            assert bool(true_words)==bool(check.recover(x,y))
            assert not check.ports(x,y,1<<check.width)
            assert not check.ports(x,1,0)
            count+=1<<check.width
            accepted+=len(true_words)
    print('centered port assignments',count,'accepted',accepted)


if __name__=='__main__':
    tiny=Curve(7,1,1,5)
    folded_ports(tiny)
    a,b=audit(tiny,(2,2),product(range(5),repeat=4),range(1,7))
    assert a*b
    audit(tiny,(4,2),product(range(5),repeat=4),[5,6,9,10])
    audit(tiny,(2,2,2),product(range(5),repeat=6),[None])
    try:
        Folded(Joint(tiny,[(None,None)]*2,(3,2)))
    except ValueError:
        pass
    else:
        raise AssertionError('padded shape incorrectly accepted')
    # Held-out public toy parameters from ../conditioning.py, checked by enumeration.
    E=Curve(3329,3,17,3407)
    vectors=[tuple((t*i*i+77*i+3*t*t+1)%E.r for i in range(1,7)) for t in range(16)]
    vectors+=[(0,0,0,0,0,0),(1,1,1,1,1,1)]
    audit(E,(16,8,8),vectors,[None,0x333,0x666])
