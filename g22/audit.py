"""Numerical audits of inequalities and a fixed-code dense endpoint."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb, factorial, log2
from incidence import dimensions, toy_table, CHAIN, FIXED


def dense():
    for m in range(3,1025):
        K=1<<((16*m*m-1).bit_length())
        beta=Q(4,K)+Q(1,2**80)
        h=Q(1,100*m)
        e=m*h+comb(m,2)*beta
        assert (2*m-2)*beta+Q(1,2)<1
        assert 6*e<1 and 1-2*e-h>(m-3)*beta
        assert 3*(2*e+h)+3*(m-2)*beta<1
    print('bucket and filling inequalities through m=1024')
    # Stronger finite criterion using the exact probability that two
    # iid coordinates coincide in bucket. Include one missing point.
    r=47
    colors=[i//2 for i in range(r)]
    h=Q(1,r)
    collision=Q(sum(colors.count(i)**2 for i in set(colors)),r*r)
    eps=3*h+3*collision
    # Here this union bound is loose. Use actual admissible fractions.
    worst=Q(0)
    for name,family,tags in (('fixed',FIXED,(1,2,3)),('mixed',CHAIN,(1,2))):
        points=list(range(1,r))
        blocks=toy_table(points,colors[1:],r,tags,family)
        z=dimensions(blocks,len(points),r)
        assert z['net']==1
        print('two-point colors finite control',name,'rows rank net',z['rows'],z['rank'],z['net'])
    r=101
    for T in (0,1,7):
        # Full slices via direct evaluation of missing and equal entries.
        fail=sum(0 in (x,y,z) or len({x,y,z})<3 for x in range(r) for y in range(r)
                 for z in [((T-x-2*y)*pow(3,-1,r))%r])
        assert Q(fail,r*r)<=Q(6,r)
        worst=max(worst,Q(fail,r*r))
    print('coarse control epsilon',eps,'actual missing/repeated maximum at r=101',worst)


def scales():
    # Power-of-two proxies are for inequalities only.
    print('m log2_r F log2_A log2_S rounded_linear_x_over_L cap_over_L')
    for m in (3,4,6,8,12):
        r=1<<240
        for f in (1,factorial(m-1)):
            low,high=0,1<<((240+m-2)//(m-1))
            while high-low>1:
                mid=(high+low)//2
                if f*mid**(m-1)>=r:
                    high=mid
                else:
                    low=mid
            L=high
            x=Q(f*L**m,r)
            B=2 if f>1 else 3
            cap=-(-(16*B*x).numerator//(16*B*x).denominator)
            assert x>=L and Q(B*x,cap)<=Q(1,16) and f*(L-1)**(m-1)<r
            print(m,240,f,f'{(240-log2(f))/m:.4f}',f'{(240-log2(f))/(m-1):.4f}',
                  f'{float(x/L):.6f}',f'{cap/L:.6f}')


def residual():
    r=7
    zero_exceptions=0
    for a in range(1,r):
        for b in range(1,r):
            for c in range(1,r):
                assert any((x+y)%r for x,y in combinations((a,b,c),2))
                for target in range(r):
                    diagonal=sum((a*x+b*x)%r==target for x in range(r))
                    assert diagonal<=1 or ((a+b)%r==0 and target==0)
                    zero_exceptions+=diagonal>1
    print('two-slot exceptional diagonal counts',zero_exceptions)


if __name__=='__main__':
    dense()
    scales()
    residual()
