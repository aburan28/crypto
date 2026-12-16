"""Minimal-width exact rolling verifier for synthetic signed-sum panels."""
from pathlib import Path
import sys
from collections import defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cycle2'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'joint'))
from network import Curve
from verifier import Joint,code


def normalized(net):
    E=net.E
    assert all(n & (n-1)==0 for n in net.sizes)
    W=[None]*net.B
    for pos,P in zip(net.L.positions,net.L.terms):
        W[pos]=P
    for pos,P in zip(net.R.positions,net.R.terms):
        W[pos]=E.neg(P)
    return W,E.neg(net.L.base)


def width(n):
    return max(0,n-1).bit_length()


class Rolling:
    """State i is a code for a live group prefix after i decisions."""
    def __init__(self,net,order=None):
        E=net.E
        self.order=tuple(range(net.B)) if order is None else tuple(order)
        B=len(self.order)
        assert sorted(self.order)==list(range(net.B)) and B>0
        weights,T=normalized(net)
        w=[weights[i] for i in self.order]
        mid=B//2
        states=[set() for _ in range(B+1)]
        states[0]={None}
        states[B]={T}
        probes=0
        for i in range(mid):
            probes+=len(states[i])
            states[i+1]=states[i]|{E.plus(x,w[i]) for x in states[i]}
        forward=states[mid]
        states[mid]=set() if mid<B else states[mid]
        for i in range(B-1,mid-1,-1):
            probes+=len(states[i+1])
            states[i]=states[i+1]|{E.plus(x,E.neg(w[i])) for x in states[i+1]}
        self.probes=probes
        self.meet=(len(forward),len(states[mid]))
        states[mid]&=forward
        # Extendability propagates from the intersection in both directions.
        trim=0
        for i in range(mid-1,-1,-1):
            trim+=len(states[i+1])
            states[i]&=states[i+1]|{E.plus(x,E.neg(w[i])) for x in states[i+1]}
        for i in range(mid,B):
            trim+=len(states[i])
            states[i+1]&=states[i]|{E.plus(x,w[i]) for x in states[i]}
        self.trim=trim
        self.sizes=[len(s) for s in states]
        self.widths=[width(n) for n in self.sizes]
        self.edges=B+sum(self.widths)
        self.degree=max(1+a+b for a,b in zip(self.widths,self.widths[1:]))
        # For tiny panels build sparse local tensors. Stable order by point code.
        ids=[{P:j for j,P in enumerate(sorted(S,key=lambda P:code(E,P)))} for S in states]
        self.transitions=[]
        for i,W in enumerate(w):
            local={}
            for P,a in ids[i].items():
                for bit,Q in enumerate((P,E.plus(P,W))):
                    if Q in ids[i+1]:
                        local[a,bit]=ids[i+1][Q]
            self.transitions.append(local)

    def vertex(self,i,before,bit,after):
        return self.transitions[i].get((before,bit))==after

    def count(self,mask=0,values=0):
        ways={0:1}
        for idx,table in zip(self.order,self.transitions):
            nxt=defaultdict(int)
            for (src,b),dst in table.items():
                if (mask>>idx)&1 and b!=((values>>idx)&1):
                    continue
                nxt[dst]+=ways.get(src,0)
            ways=nxt
        return ways.get(0,0)

    def addresses(self):
        # Only for comparing complete tiny solution sets.
        live=[(0,0)]
        for idx,table in zip(self.order,self.transitions):
            live=[(table[src,bit],z|(bit<<idx)) for src,z in live for bit in (0,1)
                  if (src,bit) in table]
        return {z for src,z in live if src==0}
