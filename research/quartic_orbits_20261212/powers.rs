//! Degree loss for the irreducible ordinary threefold polynomials in the study.
type I = i64;
type Z = i128;

pub fn drops(p:I,a:I,b:I,c:I)->(bool,bool) {
    let (p,a,b,c) = (p as Z,a as Z,b as Z,c as Z);
    let f = [1,a,b,c,p*b,p*p*a,p*p*p];
    let mut s = [0_i128;22];
    for j in 1..=21 {
        for i in 1..j.min(7) { s[j]-=f[i]*s[j-i]; }
        if j<=6 { s[j]-=(j as Z)*f[j]; }
    }
    let loses = |n:usize| {
        let w = s[n]/3;
        let q = p.pow(n as u32);
        s[n]==3*w && s[2*n]==3*(w*w-2*q) && s[3*n]==3*(w*w*w-3*q*w)
    };
    (loses(3),loses(7))
}

pub fn seventh(p:I)->Vec<(I,I,I)> {
    // S^2=-S-2.  Write alpha=x+y*S.  1,2 are quadratic residues mod 7, 3 isn't.
    let mul = |(u,v):(I,I),(x,y):(I,I)| (u*x-2*v*y,u*y+v*x-v*y);
    let tr = |(u,v):(I,I)| 2*u-v;
    let mut list = Vec::new();
    for y in -(4*p/7).isqrt()..=(4*p/7).isqrt() {
        let d = 4*p-7*y*y;
        for k in [-d.isqrt(),d.isqrt()] {
            if k*k!=d || (k+y)%2!=0 { continue; }
            let x = (k+y)/2;
            assert_eq!(x*x-x*y+2*y*y,p);
            let al = (x,y);
            let sq = mul(al,al);
            let a = -tr(mul(al,(0,1)));
            let b = (a*a-tr(mul(sq,(0,1))))/2;
            let c = (-tr(mul(mul(al,sq),(-1,-1)))-a*a*a+3*a*b)/3;
            if a>0 {
                assert_eq!(drops(p,a,b,c),(false,true));
                assert!(a%2!=0 && b%2!=0);
                list.push((a,b,c));
            }
        }
    }
    list.sort_unstable();
    list.dedup();
    list
}
