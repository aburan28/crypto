fn hankel([x,y,z,u,v]:[I;5])->i128{
    let (x,y,z,u,v)=(x as i128,y as i128,z as i128,u as i128,v as i128);
    x*(z*v-u*u)-y*(y*v-z*u)+z*(y*u-z*z)
}
fn product(p:I,a:I,b:I,c:I)->I{
    let (d,e)=(b-3*p,c-2*p*a);
    let disc=a*a*d*d-4*d.pow(3)-4*a.pow(3)*e-27*e*e+18*a*d*e;
    let norm=4*p*(b+p).pow(2)-(c+2*p*a).pow(2);
    let mut s=[3,-a,a*a-2*d,0,0,0,0];
    for i in 3..7 {s[i]=-a*s[i-1]-d*s[i-2]-e*s[i-3];}
    assert_eq!(hankel(s[..5].try_into().unwrap()),disc as i128);
    let t=std::array::from_fn(|i|4*p*s[i]-s[i+2]);
    assert_eq!(hankel(t),(disc as i128)*(norm as i128));
    disc*norm
}
