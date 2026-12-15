import math, numpy as np, json
from pdpsat.informative import build, CURVES, ELLS  # run: PYTHONPATH=. python3 -m pdpsat.fourier_null
def maxcoef(f, sup):
    F=np.fft.fft(f); F[0]=0; return float(np.max(np.abs(F))/math.sqrt(sup))
def sym_indicator(S, N):
    f=np.zeros(N); 
    for k in S: f[k]=1; f[(N-k)%N]=1
    return f
out=[]
for bits,seed in CURVES:
    ds=build(bits,seed); E,N,G=ds.E,ds.N,ds.G
    logs={}; Q=None
    for k in range(N):
        if Q is not None: logs.setdefault(Q[0],k)
        Q=E.add(Q,G)
    sup=N-1
    def sumset_spec(A):  # A: list of logs (one per class); D2 sumset of distinct pairs with signs
        A=list(A); S=set()
        for i in range(len(A)):
            for j in range(i+1,len(A)):
                for s in (A[i]+A[j], A[i]-A[j]):
                    S.add(s%N)
        S.discard(0)
        f=sym_indicator(S,N); dens=f[1:].mean(); f[1:]-=dens; f[0]=0
        return maxcoef(f,sup), dens
    fbl=[logs[P[0]] for P in ds.fb[ELLS[2]]]
    obs,dens=sumset_spec(fbl)
    # null 1: class-level permutation of the observed labels (keeps the k <-> -k symmetry)
    lab=np.array(ds.labels[2],float); ks=np.array([logs[P[0]] for P in ds.points])
    rng=np.random.default_rng(0); n1=[]
    for _ in range(20):
        y=rng.permutation(lab); f=np.zeros(N); f[ks]=y; f[(N-ks)%N]=y; f[1:]-=y.mean(); f[0]=0; n1.append(maxcoef(f,sup))
    # null 2: random factor base of the same size in log space, its sumset
    n2=[]
    for _ in range(20):
        A=rng.choice(np.arange(1,(N+1)//2),size=len(fbl),replace=False)
        n2.append(sumset_spec(A)[0])
    r={'bits':bits,'seed':seed,'observed':obs,'density':dens,
       'null_classperm_mean':float(np.mean(n1)),'null_classperm_max':float(np.max(n1)),
       'null_random_fb_mean':float(np.mean(n2)),'null_random_fb_sd':float(np.std(n2,ddof=1)),'null_random_fb_max':float(np.max(n2))}
    r['z_vs_random_fb']=(obs-r['null_random_fb_mean'])/r['null_random_fb_sd']
    print(r, flush=True); out.append(r)
json.dump(out,open('results/fourier_sumset_null.json','w'),indent=1)
