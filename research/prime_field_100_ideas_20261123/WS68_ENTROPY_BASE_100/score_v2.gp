p=40009;a=1;b=12;E=ellinit([Mod(a,p),Mod(b,p)]);
ptkey(P)=if(P==[0],p^2,lift(P[1])+p*lift(P[2]));
pool=vector(32);px=vector(32);xx=1;n=0;while(n<32,q=Mod(xx^3+a*xx+b,p);if(issquare(q),n++;px[n]=xx;pool[n]=[Mod(xx,p),sqrt(q)]);xx++);
while(!issquare(Mod(xx^3+a*xx+b,p)),xx++);qx=xx;
keys=vector(32,i,vector(32,j,vector(4,t,ptkey(elladd(E,if((t-1)%2,ellsub(E,[0],pool[i]),pool[i]),if((t-1)\2,ellsub(E,[0],pool[j]),pool[j]))))));
used=vector(32);chosen=vector(16);scores=vector(16);score_ops=0;
for(k=1,16,best=10^40;bi=0;for(c=1,32,if(!used[c],idx=concat(vector(k-1,h,chosen[h]),[c]);M=Map();S=0;for(u=1,k,for(v=1,k,for(t=1,4,key=keys[idx[u]][idx[v]][t];if(mapisdefined(M,key,&old),S+=2*old+1;mapput(~M,key,old+1),S++;mapput(~M,key,1));score_ops++)));if(S<best,best=S;bi=c)));chosen[k]=bi;used[bi]=1;scores[k]=best);
print("score_header p=",p," a=",a," b=",b," order=",ellcard(E)," pool_x=",px," qx=",qx);
print("score_result chosen_idx=",chosen," chosen_x=",vector(16,i,px[chosen[i]])," scores=",scores," precompute_ec_adds=4096 score_map_lookups=",score_ops," score_map_puts=",score_ops);
