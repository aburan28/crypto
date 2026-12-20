"""Independent directed fixed-point cover. All values are integers in units of 10^-12."""
from math import isqrt

D=10**12

def up(a,b):
    return -(-a//b)

def root(x):
    return isqrt(D*x)+1

def reject(box,mode):
    l,h,v,w,low,U,i,j=box
    if low+2*l>D or 2*i>U:
        return True
    S=D-2*(l*v//D+i)
    if S<=0:
        return True
    T=up(h*w,D)+j
    a=D-h-U
    A=D-l-low
    L=U-2*i
    k=max(0,D-up(h*w+L*D,a))*D//S
    t=max(0,D-w-up(L*D,l))*D//S
    x=k*k*S//(D*D)
    e=min(root(2*U),root(up(2*U*U,l)),up(L*D,l))
    y=max(0,D-w-e)**2//S
    z=max(0,(v-root(up(w*min(U,up(U*U,2*l)),D)))*D//A,l*v*v//(T*A))
    bonus=0
    if l>=D//10 and k*a<=D*D and t*l<=D*D:
        p=k*D//a-up(k*k,D)
        q=t*D//l-up(t*t,D)
        if min(p,q)>=0:
            x=k*k*(S+2*L)//D**2
            y=t*t*(S+2*L)//D**2
            bonus=2*L*min(p+q,p+t*t//D,q+k*k//D)//D
    N=(2*D,23*D//10,3*D)[mode]
    m=(2*D,209*D//100,3*D)[mode]
    cap=2*D-z
    d=N-2*D+(a*x+l*y+min(a,l)*bonus+(D-U)*z)//D
    charge=root(U)*12
    f=g=0
    rows=5 if mode else 4
    for _ in range(12):
        if x+f>cap or y+g>cap:
            return True
        def circ(X,F):
            return 8*rows*D*D*X//(rows*(8*D*D-X*X-z*z)-F*F)
        c=2*D-bonus-bonus*(3*min(x,y)**2+z*z)//(8*D*D)-circ(x,f)-circ(y,g)
        if c<0:
            return True
        M=c-c**3//(260*D*D)
        lhs=m*min(S*M+2*T*cap,D*M+2*T*max(0,cap-M))
        if mode==0 and 26*T*D>=S*c:
            lhs=min(lhs,(2*D-cap*cap//(32*D))*(S*c+2*T*cap))
        hi=min(N,root(up(lhs,D*D)))
        lo=max(0,d-charge)
        if lo>hi:
            return True
        need=max(0,N-hi-charge)
        f=max(f,(D*need-h*(cap-y))//A)
        g=max(g,(D*need-A*(cap-x))//h)
        used=max(0,(lo*lo*D//m-max(S-T,0)*M)//T)
        rem=2*rows*D-used-need*D//A
        if rem<0:
            return True
        V=up((139,951,2813)[mode]*((3 if mode else 2)*D-lo)+(91,275,450)[mode]*D,1000)
        charge=min(charge,root(up(U*V*rem,D*D)))
    return d>hi+charge

def verify(mode):
    boxes=[(a,b,0,D,4*D//625,D//100,0,D//200) for a,b in zip(cuts,cuts[1:])]
    count=0
    while boxes:
        box=boxes.pop()
        if reject(box,mode):
            count+=1
            continue
        widths=[box[i+1]-box[i] for i in range(0,8,2)]
        weights=(20,12,3,9)
        i=2*max(range(4),key=lambda k:widths[k]*weights[k])
        x=(box[i]+box[i+1])//2
        if x==box[i]:
            raise ValueError(box)
        boxes.extend([box[:i]+(x,)+box[i+1:],box[:i+1]+(x,)+box[i+2:]])
    print('mode',mode,'passed',count,'fixed-point boxes',flush=True)

cuts=[4*D//3125,D//5,2*D//5,621*D//1250]
for mode in [2,1,0]:
    verify(mode)
