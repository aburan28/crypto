type Perm=Vec<usize>;
fn product(a:&Perm,b:&Perm)->Perm {b.iter().map(|&x|a[x]).collect()}
fn cycles(p:&Perm)->usize {
    let mut seen=vec![false;p.len()];
    let mut c=0;
    for i in 0..p.len(){
        if seen[i]{continue;}
        c+=1;let mut j=i;
        while !seen[j]{seen[j]=true;j=p[j];}
        assert_eq!(i,j);
    }
    c
}
fn root(p:&mut [usize],mut x:usize)->usize{
    while p[x]!=x {p[x]=p[p[x]];x=p[x];}
    x
}
fn genus(m:&[Perm],involutions:usize)->usize {
    let n=m[0].len();
    let r=m.len();
    let id:Perm=(0..n).collect();
    let mut edges=id.clone();
    let mut deficit=0;
    let mut seen=vec![false;n];
    let mut todo=vec![0];
    while let Some(i)=todo.pop(){
        if seen[i]{continue;}
        seen[i]=true;
        for a in m {todo.push(a[i]);}
    }
    assert!(seen.iter().all(|&x|x));
    let mut vertices:Vec<_>=(0..2*n*r).collect();
    for (i,p) in m.iter().enumerate(){
        if i<involutions {assert_eq!(product(p,p),id);}
        deficit+=n-cycles(p);
        edges=product(&edges,p);
        // Glue the two sets of n polygons along edge i at both endpoints.
        for (a,&b) in edges.iter().enumerate(){
            for j in [i,(i+1)%r] {
                let u=root(&mut vertices,a*r+j);
                let v=root(&mut vertices,(n+b)*r+j);
                vertices[u]=v;
            }
        }
    }
    assert_eq!(edges,id);
    let v=vertices.iter().enumerate().filter(|&(i,&j)|i==j).count();
    let chi=(2*n+v) as i64-(n*r) as i64;
    assert_eq!(chi,(2*n) as i64-deficit as i64);
    assert!(chi<=2 && chi%2==0);
    (1-chi/2) as usize
}
fn main(){
    for n in [3usize,5,7,11] {
        let a:Perm=(0..n).map(|i|(n-i)%n).collect();
        let b:Perm=(0..n).map(|i|(n+1-i)%n).collect();
        let t=product(&b,&a);
        let u=product(&a,&b);
        let g3=genus(&[a.clone(),b.clone(),t.clone()],2);
        let g4=genus(&[a.clone(),b.clone(),b,a],4);
        let x:Perm=(0..2*n).map(|i|(2*n-1-i)%(2*n)).collect();
        let y:Perm=(0..2*n).map(|i|(2*n+1-i)%(2*n)).collect();
        let free=genus(&[x.clone(),y.clone(),y,x],4);
        let control=genus(&[t.clone(),t,u.clone(),u],0);
        assert_eq!((g3,g4,free,control),(0,0,1,n-1));
        println!("modulus={n} three={g3} four={g4} free={free} unrestricted={control}");
    }
}
