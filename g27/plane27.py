"""A small affine plane described entirely by graph indices."""
def plane(t):
    P=[(x,y) for x in range(t) for y in range(t)]
    lines=[tuple(i for i,(x,y) in enumerate(P)
                 if (x==h if k==t else (y-k*x)%t==h))
           for k in range(t+1) for h in range(t)]
    V=len(P)+len(lines)
    internal=[(i,t*t+j) for j,L in enumerate(lines) for i in L]
    edges=internal+[(t*t+j,V) for j in range(len(lines))]
    ports=[[] for _ in range(V+1)]
    for i,(a,b) in enumerate(edges):
        ports[a].append(i)
        ports[b].append(i)
    assert [len(c) for c in ports]==[t+1]*V+[t*(t+1)]
    assert len(set(map(tuple,ports)))==V+1
    return P,lines,edges,ports
