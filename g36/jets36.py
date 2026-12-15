"""Small quadratic fields. Ordinary expansion coefficients, with no derivative factorials."""
from itertools import product


class Field:
    def __init__(self,p):
        self.p=p
        h=next(t for t in range(2,p) if pow(t,(p-1)//2,p)==p-1)
        self.q=range(p*p)
        def pack(a,b):
            return a%p+p*(b%p)
        def times(x,y):
            a,b=x%p,x//p
            c,d=y%p,y//p
            return pack(a*c+h*b*d,a*d+b*c)
        self.m=[[times(x,y) for y in self.q] for x in self.q]
        self.s=[[pack(x%p+y%p,x//p+y//p) for y in self.q] for x in self.q]
        self.n=[row.index(0) for row in self.s]
        self.i=[0]+[row.index(1) for row in self.m[1:]]

    def add(self,*values):
        z=0
        for v in values:
            z=self.s[z][v]
        return z

    def rank(self,cols):
        basis={}
        for v in cols:
            z=v[:]
            for j,c in enumerate(z):
                if not c:
                    continue
                if j not in basis:
                    basis[j]=[self.m[x][self.i[c]] for x in z]
                    break
                z=[self.s[x][self.n[self.m[c][y]]] for x,y in zip(z,basis[j],strict=True)]
        return len(basis)


def fixture(p,a,c):
    F=Field(p)
    m=F.m
    pts=[(x,y) for x,y in product(F.q,repeat=2)
         if m[y][y]==F.add(m[m[x][x]][x],m[a][x],c)]
    return F,pts


def series(F,a,c,V,Q,D):
    # Scalar relative to the invariant differential. Return also the
    # residue after multiplying by its leading coefficient.
    m,s,n,inv=F.m,F.s,F.n,F.i
    L=D+5
    def times(x,y):
        return [F.add(*(m[x[j]][y[k-j]] for j in range(k+1))) for k in range(L)]
    def scale(x,a):
        return [m[v][a] for v in x]
    def divide(num,den,count):
        assert den[0]
        z=[]
        for k in range(count):
            w=F.add(*(m[z[j]][den[k-j]] for j in range(k)))
            z.append(m[inv[den[0]]][s[num[k]][n[w]]])
        return z
    X,Y=Q
    if V is None:
        # z=-x/y and U=1/x. U=z^2(1+a U^2+c U^3).
        U=[0]*L
        U[2]=1
        for j in range(3,L):
            pair=times(U,U)
            U[j]=s[m[a][pair[j-2]]][m[c][times(U,pair)[j-2]]]
        den=scale(U,n[X])
        den[0]=1
        num=[1]+scale(U,n[Y])[:-1]
        coeff=divide(num,den,D+2)
        return coeff[0],coeff[1:]
    x,y=V
    xx=[x]+[0]*(L-1)
    yy=[y]+[0]*(L-1)
    g=s[m[3][m[x][x]]][a]
    if y:
        xx[1]=1
        unit=inv[m[2][y]]
        rhs=times(xx,times(xx,xx))
        for j in range(1,L):
            yy[j]=m[unit][F.add(rhs[j],m[a][xx[j]],n[times(yy,yy)[j]])]
    else:
        yy[1]=1
        assert g
        unit=inv[g]
        for j in range(1,L):
            xx[j]=m[unit][s[times(yy,yy)[j]][n[times(times(xx,xx),xx)[j]]]]
    assert times(yy,yy)==[F.add(b,m[a][v],c if k==0 else 0)
                          for k,(b,v) in enumerate(zip(times(xx,times(xx,xx)),xx))]
    den=xx[:]
    den[0]=s[x][n[X]]
    num=scale(yy,n[1])
    num[0]=n[s[y][Y]]
    j=next(k for k,v in enumerate(den) if v)
    if not j:
        return 0,divide(num,den,D+1)
    assert not any(num[:j-1])
    z=divide(num[j-1:],den[j:],D+2)
    return m[z[0]][unit],z[1:]


def check(p,a,c):
    F,pts=fixture(p,a,c)
    rat=[None]+[(x,y) for x,y in pts if max(x,y)<p]
    aux=[Q for Q in pts if Q not in rat]
    assert len(pts)+1==p*p+1-((p+1-len(rat))**2-2*p)
    tests=opp=two=0
    for Q in pts:
        for V in [None]+pts:
            res,z=series(F,a,c,V,Q,1)
            assert res==(1 if V is None else p-1 if V==Q else 0)
            tests+=1
            opp+=int(V==(Q[0],F.n[Q[1]]) and V!=Q)
            two+=int(V==Q and not Q[1])
    print('field a c rational auxiliary residues opposite double',p,a,c,len(rat),len(aux),tests,opp,two)
    if (p,a,c)!=(7,2,1):
        return
    D=13
    cols=[]
    # Each column is one scalar jet as a function of all auxiliary choices.
    tables=[[series(F,a,c,V,Q,D)[1] for Q in aux] for V in rat]
    for d in range(D+1):
        for V,H in zip(rat,tables,strict=True):
            col=[z[d] for z in H]
            if V is None and d==0:
                assert not any(col)
            else:
                cols.append(col)
        rank=F.rank(cols)
        inc=F.rank(cols+[[1]*len(aux)])-rank
        if len(rat)*(d+1)<len(aux):
            assert inc==1 and rank==len(cols)
        if d in (0,1,p-1,p,8,9,10,D):
            print('order, independent probes, extra rank for constant',d,rank,inc)
    assert inc==0
    # Small affine combination of references annihilating selected probes.
    selected=[z for H in tables for z in [[v[0] for v in H],[v[2] for v in H]]]
    A=[row[:] for row in selected]+[[1]*len(aux)]
    goal=[0]*len(selected)+[1]
    pivots=[]
    for j in range(len(aux)):
        k=len(pivots)
        row=next((i for i in range(k,len(A)) if A[i][j]),None)
        if row is None:
            continue
        for B in (A,goal):
            B[k],B[row]=B[row],B[k]
        h=F.i[A[k][j]]
        A[k]=[F.m[h][x] for x in A[k]]
        goal[k]=F.m[h][goal[k]]
        for i in range(len(A)):
            if i!=k and A[i][j]:
                h=F.n[A[i][j]]
                A[i]=[F.s[x][F.m[h][y]] for x,y in zip(A[i],A[k],strict=True)]
                goal[i]=F.s[goal[i]][F.m[h][goal[k]]]
        pivots.append(j)
    weights=[0]*len(aux)
    for j,v in zip(pivots,goal):
        weights[j]=v
    assert F.add(*weights)==1
    assert all(not F.add(*(F.m[w][x] for w,x in zip(weights,row))) for row in selected)
    print('simultaneous zero jets, nonzero reference weights',len(selected),sum(bool(x) for x in weights))


if __name__=='__main__':
    check(5,1,0)
    check(7,2,1)
