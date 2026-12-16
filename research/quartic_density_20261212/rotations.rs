type I=i64;
type M=[[I;2];2];
fn det([[a,b],[c,d]]:M)->I{a*d-b*c}
fn mul(x:M,y:M)->M{
    std::array::from_fn(|i|std::array::from_fn(|j|x[i][0]*y[0][j]+x[i][1]*y[1][j]))
}
fn scale(x:M,t:I)->M{x.map(|row|row.map(|a|a*t))}
fn gcd(mut a:I,mut b:I)->I{while b!=0{(a,b)=(b,a%b);}a.abs()}
fn smith(x:M)->[I;2] {
    let g=x.into_iter().flatten().fold(0,gcd);
    [g,det(x).abs()/g]
}
fn dual([[a,b],[c,d]]:M,l:I)->M{
    // numerator of (x/l)^(-T) in the same denominator
    let q=det([[a,b],[c,d]]);
    [[d,-c],[-b,a]].map(|row|row.map(|t|{
        assert_eq!(t*l*l%q,0);
        t*l*l/q
    }))
}
fn divisors(x:M,l:I)->[I;6]{
    let y=dual(x,l);
    assert_eq!(mul(x,[[y[0][0],y[1][0]],[y[0][1],y[1][1]]]),[[l*l,0],[0,l*l]]);
    let ([a,b],[c,d])=(smith(x),smith(y));
    let mut div=[a,b,c,d,l,l];div.sort_unstable();div
}
fn tangent(p:I){
    // d/dt of G D G^t at I for each skew coordinate, plus three diagonal directions.
    let mut jac=[[0;6];6];
    let basis=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)];
    for (j,&(a,b)) in basis.iter().enumerate(){
        let mut s=[[0_i64;3];3];
        if a==b {s[a][a]=1;}else{
            let mut k=[[0;3];3];
            k[a][b]=1;k[b][a]=-1;
            for x in 0..3 {for y in 0..3 {s[x][y]=k[x][y]*(y as I)+k[y][x]*(x as I);}}
        }
        for (i,&(x,y)) in basis.iter().enumerate(){jac[i][j]=s[x][y];}
    }
    for (i,row) in jac.iter().enumerate(){
        for (j,x) in row.iter().enumerate(){assert_eq!(*x%p!=0,i==j);}
    }
}
fn main(){
    let fields=[5,7,11,13,17,19,23,29,31,43,61,101];
    for p in fields {tangent(p);}
    let mut small=0;
    for l in [5_i64,13,17,29,37,41] {
        let (x,y)=(1..=l.isqrt()).find_map(|x|{
            let y=(l-x*x).isqrt();
            (x>y && x*x+y*y==l).then_some((x,y))
        }).unwrap();
        let (a,b)=(x*x-y*y,2*x*y);
        let m=[[a,-b],[b,a]];
        assert_eq!(divisors(m,l),[1,1,l,l,l*l,l*l]);
        let u=(0..b).find(|t|(t*a-1)%b==0).unwrap();
        let v=(1-u*a)/b;
        let left=[[a,-v],[b,u]];
        let right=[[1,v*a-u*b],[0,1]];
        assert_eq!((det(left),det(right)),(1,1));
        let f=mul([[1,0],[0,l]],right);
        let g=mul(left,[[l,0],[0,l*l]]);
        for mat in [f,g] {assert_eq!(divisors(mat,l),[1,l,l,l,l,l*l]);}
        assert_eq!(mul(g,f),scale(m,l));
        assert_eq!(mul(dual(g,l),dual(f,l)),scale(m,l));
        let orders=fields.map(|p|{
            if p==l{return 0;}
            let r=(1..p).find(|i|i*l%p==1).unwrap();
            let mut z=[[1,0],[0,1]];
            for k in 1..=p+1 {
                z=scale(mul(z,m),r).map(|row|row.map(|t|t.rem_euclid(p)));
                if z==[[1,0],[0,1]] {return k;}
            }
            unreachable!()
        });
        small+=orders.iter().filter(|&&k|k>0 && k<=4).count();
        println!("l={l} numerator={a},{b} smith=pass moves=pass orders={orders:?}");
    }
    assert!(small>0);
    println!("small_orders_1_to_4={small} tangent_rank=6");
}
