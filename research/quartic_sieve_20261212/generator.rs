struct Check {
    packed:Vec<U>, back:Vec<U>, log:Vec<U>, pow:Vec<U>,
    square:Vec<I>, xs:Vec<(U,U)>,
}
fn expand(mut x:U,p:U,d:U)->Vec<U> {
    let mut v=vec![];
    for _ in 0..d { v.push(x%p); x/=p; }
    v
}
impl Check {
    fn new(p:U,n:U)->Self {
        let q=p.pow(n as u32);
        let packed:Vec<_>=(0..q).map(|i|expand(i,p,n).iter().rev().fold(0,|a,&v|2*p*a+v)).collect();
        let back:Vec<_>=(0..(2*p).pow(n as u32)).map(|i|expand(i,2*p,n).iter().rev().fold(0,|a,&v|p*a+v%p)).collect();
        // Find a quotient in which multiplication by T cycles through every
        // nonzero element, so every nonzero residue is a unit.
        for code in (1..q).rev() {
            let coeffs=expand(code,p,n);
            let mut pow=vec![];
            let mut x=1;
            let mut seen=vec![false;q];
            while x!=0 && !seen[x] {
                seen[x]=true;
                pow.push(x);
                let lead=x/(q/p);
                let red=coeffs.iter().rev().fold(0,|z,v|z*p+(lead*v)%p);
                x=back[packed[x*p%q]+packed[red]];
            }
            if x!=1 || pow.len()!=q-1 {continue;}

            let mut log=vec![0;q];
            for (i,&v) in pow.iter().enumerate(){log[v]=i;}
            pow.extend_from_within(..);
            let mut square=vec![0;q];
            square[0]=1;
            for i in 0..q-1 {square[pow[2*i]]+=1;}
            let mut xs=vec![(0,1)];
            let mut used=vec![false;q-1];
            for i in 0..q-1 {
                if used[i] {continue;}
                let (mut j,mut count)=(i,0);
                while !used[j] {
                    used[j]=true;
                    count+=1;
                    j=j*p%(q-1);
                }
                assert!(j==i && (count==1 || count==n));
                xs.push((pow[i],count));
            }
            println!("  q={q} generator_power={coeffs:?}");
            return Self{packed,back,log,pow,square,xs};
        }
        unreachable!()
    }
    fn add(&self,a:U,b:U)->U {self.back[self.packed[a]+self.packed[b]]}
    fn mul(&self,a:U,b:U)->U {
        if a==0 || b==0 {0} else {self.pow[self.log[a]+self.log[b]]}
    }
    fn polynomial(&self,v:&[U],x:U)->U {
        v.iter().rev().fold(0,|z,&a|self.add(a,self.mul(z,x)))
    }

}
