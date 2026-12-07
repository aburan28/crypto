//! Independent reuse of v7's torus trace/lift logic for public E40 Dickson bases.
//! Does not construct H_B or use target points, scalars, or parent's census code.
#[derive(Clone,Copy,PartialEq,Eq)]
struct Fp2(u64,u64);
struct Field { p:u64, adds:u64, muls:u64, invs:u64 }
impl Field {
 fn new(p:u64)->Self{Self{p,adds:0,muls:0,invs:0}}
 fn add(&mut self,a:u64,b:u64)->u64{self.adds+=1;((a as u128+b as u128)%self.p as u128) as u64}
 fn sub(&mut self,a:u64,b:u64)->u64{self.adds+=1;if a>=b{a-b}else{self.p-(b-a)}}
 fn mul(&mut self,a:u64,b:u64)->u64{self.muls+=1;((a as u128*b as u128)%self.p as u128) as u64}
 fn pow(&mut self,mut a:u64,mut e:u64)->u64{let mut z=1;while e>0{if e&1==1{z=self.mul(z,a)}e>>=1;if e>0{a=self.mul(a,a)}}z}
 fn inv(&mut self,a:u64)->u64{assert_ne!(a,0);self.invs+=1;self.pow(a,self.p-2)}
 fn cmul(&mut self,z:Fp2,w:Fp2)->Fp2{let a=self.mul(z.0,w.0);let b=self.mul(z.1,w.1);let c=self.mul(z.0,w.1);let d=self.mul(z.1,w.0);Fp2(self.sub(a,b),self.add(c,d))}
 fn cpow(&mut self,mut z:Fp2,mut e:u64)->Fp2{let mut out=Fp2(1,0);while e>0{if e&1==1{out=self.cmul(out,z)}e>>=1;if e>0{z=self.cmul(z,z)}}out}
 fn rhs(&mut self,x:u64)->u64{let x2=self.mul(x,x);let x3=self.mul(x2,x);let tri=self.mul(3,x);let t=self.sub(x3,tri);self.add(t,40%self.p)}
 fn dickson(&mut self,mut x:u64,b:u64)->u64{let mut n=b;while n>1{let xx=self.mul(x,x);x=self.sub(xx,2);n>>=1;}x}
}
fn census(p:u64,b:u64,seed:u64){
 assert!(p%4==3&&(p+1)%(4*b)==0);
 let mut f=Field::new(p);
 let a2=f.mul(seed,seed);let denp=f.add(a2,1);let den=f.inv(denp);
 let re0=f.sub(a2,1);let re=f.mul(re0,den);
 let im0=f.mul(2,seed);let im=f.mul(im0,den);
 let g=Fp2(re,im);
 assert!(f.cpow(g,p+1)==Fp2(1,0));
 assert!(f.cpow(g,(p+1)/2)==Fp2(p-1,0));
 let z=f.cpow(g,(p+1)/(4*b));
 assert!(f.cpow(z,2*b)==Fp2(p-1,0));
 let step=f.cmul(z,z);let mut cur=z;let mut roots=Vec::with_capacity(b as usize);
 for _ in 0..b{let x=f.add(cur.0,cur.0);assert_eq!(f.dickson(x,b),0);roots.push(x);cur=f.cmul(cur,step);}
 roots.sort_unstable();roots.dedup();assert_eq!(roots.len(),b as usize);
 let mut lifted=0usize;let mut zero=0usize;
 for x in roots{let y2=f.rhs(x);if y2==0{zero+=1;lifted+=1;}else if f.pow(y2,(p-1)/2)==1{lifted+=1;}}
 println!("p={} B={} seed={} L={} zero_ordinate={} field_adds={} field_muls={} field_invs={}",p,b,seed,lifted,zero,f.adds,f.muls,f.invs);
}
fn main(){census(8191,8,4);census(8191,16,4);census(131071,16,5);let p=(1u64<<61)-1;for b in [4096u64,8192,16384,32768]{census(p,b,4);}}
