# count integer pairs x1<x2<=X with f(x1)f(x2) a perfect square in Z (=> P1+P2 has rational x over Q-twist), minimal-model-sized coefficients
import math, sys
from collections import Counter
def sqfree(n):
    n=abs(n); d=1; q=2
    while q*q<=n:
        e=0
        while n%q==0: n//=q; e+=1
        if e&1: d*=q
        q+=1 if q==2 else 2
    return d*n
for (a,b,X) in ((670,16798,1500),(-4131,282008,3000),(41,-1217,3000)):
    c=Counter(); 
    for x in range(1,X+1):
        v=x**3+a*x+b
        if v>0: c[sqfree(v)]+=1
    pairs=sum(k*(k-1)//2 for k in c.values())
    print(f"a={a} b={b} X={X}: x with f(x)>0: {sum(c.values())}, distinct squarefree parts {len(c)}, same-class pairs {pairs} (all pairs ~{X*X//2}); max class {max(c.values())}")
