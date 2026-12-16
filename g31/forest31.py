"""Rank via a spanning forest of the endpoint multigraph. Toy primes only."""
from pathlib import Path
import sys
import numpy as np

root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'g30'))
from linear30 import echelon


def forest(rows,vertices,anchors,q,r):
    # Rows use adjacent endpoint indices in [0,vertices) followed by shared
    # point IDs in [vertices,vertices+anchors). Signs apply only to tags.
    parent=list(range(vertices))
    tree=[[] for _ in parent]
    chords=[]
    def find(u):
        while u!=parent[u]:
            parent[u]=parent[parent[u]]
            u=parent[u]
        return u
    def add(vec,row,d):
        ids,i,s=row
        for j in ids[2:]:
            vec[j-vertices]+=d
        vec[anchors+i]+=d*s
    for row in rows:
        i,j=row[0][:2]
        a,b=find(i),find(j)
        if a!=b:
            parent[b]=a
            tree[i].append((j,row,1))
            tree[j].append((i,row,-1))
        else:
            chords.append(row)
    pot=np.zeros((vertices,anchors+q),dtype=np.int64)
    seen=set()
    for i in range(vertices):
        if i in seen:
            continue
        seen.add(i)
        todo=[i]
        while todo:
            a=todo.pop()
            for j,row,d in tree[a]:
                if j not in seen:
                    seen.add(j)
                    pot[j]=pot[a]
                    add(pot[j],row,d)
                    todo.append(j)
    assert len(rows)-len(chords)==vertices-len(set(find(i) for i in range(vertices)))
    # Process only a basis of prior chords on each iteration.
    base=np.zeros((0,anchors+q),dtype=np.int64)
    h=g=0
    active=0
    for u in range(0,len(chords),512):
        batch=chords[u:u+512]
        Y=np.zeros((len(batch),anchors+q),dtype=np.int64)
        for v,row in zip(Y,batch):
            i,j=row[0][:2]
            v[:]=pot[i]-pot[j]
            add(v,row,1)
        Y%=r
        active+=int(Y[:,anchors:].any(axis=1).sum())
        A=np.vstack((base,Y))
        (h,g),_=echelon(A,r,anchors)
        base=A[:h+g].copy()
    return len(rows)-len(chords)+h,g,len(chords),active


def literal(rows,vertices,anchors,q,r):
    n=vertices+anchors
    M=np.zeros((len(rows),n+q),dtype=np.int64)
    for v,(I,i,s) in zip(M,rows):
        v[list(I)]=1
        v[n+i]=s%r
    return echelon(M,r,n)[0]
