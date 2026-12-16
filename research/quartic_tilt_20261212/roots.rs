type Z=i128;
fn coeff([x,y,z]:[Z;3])->[Z;3] {[-x-y-z,x*y+x*z+y*z,-x*y*z]}
fn shift([a,b,c]:[Z;3],t:Z)->[Z;3] {
    [a+3*t,b+2*t*a+3*t*t,c+t*b+t*t*a+t*t*t]
}
fn inspect([x,y,z]:[Z;3],m:Z)->(usize,bool,Z,Z) {
    // Lengths in integer grid units, weight squared in units m^(-12).
    let [a,b,c]=coeff([x,y,z]);
    let g=y-x;
    let h=z-x;
    let l=x+2*m;
    let r=2*m-z;
    let d=g.min(l);
    let e=h.min(r);
    let disc=a*a*b*b-4*b.pow(3)-4*a.pow(3)*c-27*c*c+18*a*b*c;
    let p=m*m;
    let w=(g*h*(h-g)).pow(2)*[x,y,z].map(|v|4*p-v*v).iter().product::<Z>();
    let sheared=c+4*p*a;
    assert_eq!(w,disc*(4*p*(b+4*p).pow(2)-sheared*sheared));
    for t in [-2*m,2*m] {
        assert_eq!(shift([a,b,c],t)[2],sheared+t*(b+4*p));
    }
    let n=m.min(l).min(r+h).max(g);
    let k=n*n*d*g*h.pow(3)*e; // K^2 times m^8
    // Exact upper and lower powers of two. Assert strict separation
    // before accepting the comparison K^18 <= 64^18 W^16.
    assert!(m.count_ones()==1 && k>0 && w>0);
    assert!(9*(k.ilog2()+1)+24*m.ilog2() <= 108+8*w.ilog2());
    let mut step=1;
    while 2*step<=g {step*=2;}
    // Four times the original grid denominator permits steps below 1.
    let v=if l<g {-8*m} else {(4*x).div_euclid(step)*step};
    let s=8*m;
    let poly=[4*a,16*b,64*c];
    let first=shift(poly,v);
    let last=shift(poly,s);
    assert_eq!(first,coeff([x,y,z].map(|t|4*t-v)));
    assert_eq!(last,coeff([x,y,z].map(|t|4*t-s)));
    let small=d*g*h;
    let other=r*h*h;
    let mut narrow=false;
    let mut test=|value:Z,width:Z| {
        assert!(value.abs()<=64*width);
        narrow|=16*value.abs()>width;
    };
    let which=if r>=g {
        let anchor=if r>=h {v} else {s};
        test(poly[0]+2*v+anchor,4*e);
        test(first[1],16*g*h);
        test(first[2],64*small);
        0
    } else {
        test(poly[0]+2*v+s,4*g);
        let (start,end,t,u)=if small<=other {(first,last,v,s)} else {(last,first,s,v)};
        let delta=u-t;
        let divided=start[1]+delta*start[0]+delta*delta;
        assert_eq!(delta*divided,end[2]-start[2]);
        assert!(delta.abs()>=h && delta.abs()<=16*h);
        test(delta*divided,64*small.max(other));
        test(start[2],64*small.min(other));
        1+usize::from(small>other)
    };
    // Test both frequency substitutions at an integral slope.
    let t=4*y;
    let diff=t-v;
    let u=s-v;
    let freq=[diff*diff-u*diff,diff,1];
    assert_eq!(freq[0]+u*freq[1]+2*v*freq[1]+v*v,t*t);
    assert_eq!(freq[0]+u*freq[1],freq[1]*freq[1]);
    let tilde=t*t-64*p;
    assert_eq!(tilde*poly[0]+t*poly[1]+poly[2]+64*p*poly[0],t*t*poly[0]+t*poly[1]+poly[2]);
    assert_eq!(tilde+64*p,t*t);
    (which+3*usize::from(l<g),narrow,k,w)
}
fn grid(m:Z) {
    let (mut total,mut zero,mut reflected,mut misses)=(0,0,0,0);
    let mut branches=[0;6];
    for x in -2*m+1..2*m {for y in x+1..2*m {for z in y+1..2*m {
        total+=1;
        zero+=Z::from(x+y+z==0);
        let turn=y-x>z-y;
        reflected+=Z::from(turn);
        let (kind,narrow,_,_)=inspect(if turn {[-z,-y,-x]} else {[x,y,z]},m);
        branches[kind]+=1;
        misses+=Z::from(narrow);
    }}}
    assert_eq!(total,(4*m-1)*(4*m-2)*(4*m-3)/6);
    assert!(misses>0);
    println!("m={m} total={total} reflected={reflected} trace_zero={zero} branches={branches:?} narrow={misses} cost_pass={total}");
}
fn corner() {
    let mut failed=0;
    for j in 2..=12 {
        let m=1i128<<j;
        let (_,_,k,w)=inspect([1-2*m,2-2*m,3-2*m],m);
        assert_eq!(k,16);
        assert_eq!(w,24*(4*m-1)*(4*m-2)*(4*m-3));
        assert!(w>24*27*m.pow(3) && w<24*64*m.pow(3));
        failed+=usize::from(k*m.pow(4)>w);
        println!("corner={j} K2_scaled={k} W2_scaled={w}/{} linear_miss={}",m.pow(3),k*m.pow(4)>w);
    }
    assert!(failed>0);
}
fn main() {
    for m in [16,32,64] {grid(m);}
    corner();
}
