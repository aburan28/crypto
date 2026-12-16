"""Edge counts and normalized degree prices. Unit multipliers are not run times."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
from size import ceildiv, degree_price, optimize


def joint(b,B,c):
    h=b+1
    assert 1<=c<=h
    E=h+B*c
    D=max(ceildiv(B,2)+ceildiv(h,c),c)
    return max(E,degree_price(D)),E,D,c


def best_two(b,B):
    best=joint(b,B,1)
    for c in range(2,b+2):
        if b+1+c*B>best[0]:
            break
        best=min(best,joint(b,B,c))
    return best


def grouped(b,B,J):
    H=2*b+1
    best=best_two(b,B)+(2,)
    for g in range(3,B+1):
        if (g-1)*H+B+(g-2)*J>best[0]:
            break
        for c in range(1,H+1):
            E=(g-1)*H+B*c+(g-2)*J
            if E>best[0]:
                break
            D=max(ceildiv(B,g)+ceildiv(H,c),c)
            best=min(best,(max(E,degree_price(D)),E,D,c,g))
    return best


def check():
    for b in range(3,15):
        for B in range(b-1,b+2):
            J=2*b+1
            best=float('inf')
            for g in range(2,B+1):
                H=b+1 if g==2 else 2*b+1
                for v in range(1,H+1):
                    slices=len(range(0,H,v))
                    E=(g-1)*H+B*slices+(g-2)*J
                    D=max(slices,(B+g-1)//g+v)
                    while E**9<D**10:
                        E+=1
                    best=min(best,E)
            assert grouped(b,B,J)[0]==best
    print('independent optima matched',36)
    for b in (64,128,256,512,1024):
        E=2*b-1
        D=b+ceildiv(b-1,2)
        print('folded b',b,'E',E,'D',D,'s',max(E,degree_price(D)))


if __name__=='__main__':
    check()
    print('b B=b | direct E D s | best two s c | grouped s c g | G7 s (J=H; front degrees only)')
    for b in (16,64,128,256,512,1024,4096,65536,2**20,2**28,2**36,2**52):
        J=2*b+1
        s,e,d,_=joint(b,b,1)
        t,_,_,c=best_two(b,b)
        p,_,_,q,g=grouped(b,b,J)
        old=optimize(b,b,J)[0] if b<=2**20 else '-'
        print(b,e,d,s,t,c,p,q,g,old)
