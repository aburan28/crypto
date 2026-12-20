"""Direct counts, scalar changes of coordinates and batch products."""
from itertools import product,combinations
import numpy as np


def fourth(A):
    Z=A@A.T.conj()
    return float(np.sum(np.abs(Z)**2))


def transforms():
    M=7
    x=np.arange(M)
    u,v=x[:,None],x[None,:]
    maps=np.array([(a,b,c,d) for a,b,c,d in product(range(M),repeat=4)
                   if (a*d-b*c)%M])
    a,b,c,d=[col[:,None,None] for col in maps.T]
    # Include translations, constant forms, and swaps of both axes.
    slope=(a*u+b*v+2)%M
    offset=(c*u+d*v+3)%M
    cases=tight=0
    worst_error=0
    for size in range(1,4):
        for T in combinations(range(M),size):
            w=max(1,3//size)
            theta=w/M
            lam=size*theta
            F=sum(((slope*y+offset)%M<w).astype(int) for y in T)
            G=F-lam
            assert np.allclose(F.mean(axis=(1,2)),lam)
            assert np.allclose((G**2).mean(axis=(1,2)),lam*(1-theta))
            A=np.fft.fft2(G,axes=(-2,-1))/(M*M)
            f=np.fft.fft(np.arange(M)<w)/M
            # Independently place character coefficients.
            expected=np.zeros_like(A)
            rows=np.arange(len(maps))
            for y in T:
                for k in range(1,M):
                    i=k*(maps[:,0]*y+maps[:,2])%M
                    j=k*(maps[:,1]*y+maps[:,3])%M
                    assert (expected[rows,i,j]==0).all()
                    expected[rows,i,j]=f[k]*np.exp(2j*np.pi*k*(2*y+3)/M)
            worst_error=max(worst_error,float(np.abs(A-expected).max()))
            assert np.allclose(A,expected)
            # The bound uses the nonconstant direction for rows.
            rows_first=maps[:,0]!=0
            B=A.copy()
            B[~rows_first]=A[~rows_first].transpose(0,2,1)
            mass=np.abs(B)
            row=mass.sum(axis=2)
            col=mass.sum(axis=1)
            cap=theta*col.max(axis=1)*(row**2).sum(axis=1)
            gram=G@G.transpose(0,2,1)/(M*M)
            psi=(gram**2).sum(axis=(1,2))
            assert (psi<=cap+1e-11).all()
            tight+=int(np.isclose(psi,cap).sum())
            occ=(F>0).astype(float)
            p=occ.mean(axis=(1,2))
            rank=np.linalg.matrix_rank(occ)
            assert (p<=4*np.sqrt(rank*psi)+1e-11).all()
            assert np.allclose(psi,(np.linalg.svd(A,compute_uv=False)**4).sum(axis=1))
            cases+=len(maps)
    assert worst_error<1e-12
    print('M invertible_maps cases tight error_below_1e-12',M,len(maps),cases,tight,True)


def joint():
    M=17
    a,c=np.arange(M)[:,None],np.arange(M)[None,:]
    G=[]
    flags=[]
    for T in ((1,2,3),(0,6,9)):
        F=sum(((a*y+c)%M<2).astype(int) for y in T)
        g=F-6/M
        G.append(g)
        flags.append((F>0).astype(float))
        # Low-pass approximation in the original slope and offset.
        spec=np.fft.fft(g,axis=1)/M
        for K in range(1,9):
            keep=spec.copy()
            keep[:,[k for k in range(M) if min(k,M-k)>K]]=0
            y=np.fft.ifft(keep*M,axis=1).real
            assert ((g-y)**2).mean()<=len(T)/(2*K)+1e-11
            assert np.linalg.matrix_rank(y,tol=1e-9)<=2*K
    W=np.kron(*G)
    B=np.kron(*flags)
    psi=fourth(W/M**2)
    assert np.isclose(psi,fourth(G[0]/M)*fourth(G[1]/M))
    # A mixed report that abstains on a joint condition.
    mixed=B.copy()
    mixed[(np.indices(B.shape).sum(axis=0)%3)==0]=0
    for Z in (B,mixed):
        p=Z.mean()
        rank=np.linalg.matrix_rank(Z)
        assert (Z*W).mean()>=p/4-1e-12
        assert p<=16*np.sqrt(rank*psi)+1e-12
    print('joint_shape product_fourth_moment_checks mixed_one_sided',W.shape,True,True)


def affine_flats():
    # Independently enumerate all translates of every subspace of F_7^4.
    # Take the spectrum directly from products of centered counts.
    M=7
    a,c=np.indices((M,M))
    theta=1/M
    G=[sum(((a*y+c)%M==0).astype(float) for y in T)-len(T)*theta
       for T in ((1,2,3),(0,2,6))]
    W=G[0][:,:,None,None]*G[1][None,None,:,:]
    mass=np.abs(np.fft.fftn(W)/W.size)**2
    for d in range(5):
        values=np.array(list(product(range(M),repeat=d)),dtype=int)
        shifts=np.array(list(product(range(M),repeat=4-d)),dtype=int)
        flat_count=directions=0
        peak=0
        for piv in combinations(range(4),d):
            free=[j for j in range(4) if j not in piv]
            pos=[(i,j) for i,h in enumerate(piv) for j in free if j>h]
            basis=np.zeros((d,4),dtype=int)
            for i,j in enumerate(piv):
                basis[i,j]=1
            offsets=np.zeros((len(shifts),4),dtype=int)
            offsets[:,free]=shifts
            for coeffs in product(range(M),repeat=len(pos)):
                for ij,v in zip(pos,coeffs):
                    basis[ij]=v
                points=((values@basis)[None,:,:]+offsets[:,None,:])%M
                total=mass[tuple(points.transpose(2,0,1))].sum(axis=1)
                assert np.isclose(total.sum(),mass.sum())
                peak=max(peak,float(total.max()))
                flat_count+=len(shifts)
                directions+=1
        assert directions==[1,400,2850,400,1][d]
        assert peak<=theta**(4-d)+1e-12
        print('flat_dimension directions translates bound',d,directions,flat_count,True)


def adverse():
    # A low-rank real input can have a very high-rank nonlinear decoding.
    for k in (3,5,7):
        X=np.array(list(product(range(2),repeat=k)))
        score=X@X.T
        raw=np.linalg.matrix_rank(score)
        decoded=np.linalg.matrix_rank(1-2*(score%2))
        assert raw==k and decoded==2**k
        print('inner_product_rank parity_sign_rank',raw,decoded)
    # A batch with one slope supplied globally is strongly correlated.
    # The fourth moment of the joint centered product no longer factors.
    a,c=np.arange(7)[:,None],np.arange(7)[None,:]
    G=sum(((a*x+c)%7<1).astype(int) for x in (0,2,4))-3/7
    H=(G[:,:,None]*G[:,None,:]).reshape(7,49)
    assert not np.isclose(fourth(H/np.sqrt(H.size)),fourth(G/7)**2)
    print('same_slope_product_identity_fails',True)


if __name__=='__main__':
    transforms()
    joint()
    affine_flats()
    adverse()
