\\ Frozen exact CM endomorphism image screen for EC100 item 8.
p=1009;r=79;E=ellinit([Mod(0,p),Mod(3,p)]);
G=[Mod(378,p),Mod(580,p)];z=Mod(374,p);
if(ellcard(E)!=948 || ellorder(E,G)!=r || z^3!=1 || z==1,error("curve anchor"));
omega(P)=if(P==[0],[0],[z*P[1],P[2]]);
if(omega(G)!=ellmul(E,G,55),error("CM eigenvalue anchor"));
alphap(P,a,b)=elladd(E,ellmul(E,P,a),ellmul(E,omega(P),b));
check()={my(ia=vector(r),ib=vector(r),P,da=0,db=0,seen);
  for(k=0,r-1,
    P=ellmul(E,G,k);ia[k+1]=alphap(P,1,-1);ib[k+1]=alphap(P,24,1);
    if(ia[k+1]!=ellmul(E,G,(25*k)%r),error("alpha A scalar identity"));
    if(ib[k+1]!=[0],error("alpha B scalar identity"));
  );
  for(i=1,r,
    seen=0;for(j=1,i-1,if(ia[i]==ia[j],seen=1));if(!seen,da++);
    seen=0;for(j=1,i-1,if(ib[i]==ib[j],seen=1));if(!seen,db++);
  );
  if(da!=79 || db!=1,error("image cardinality guard"));
  print("p=",p," curve_order=",ellcard(E)," subgroup_order=",r,
    " omega_eigenvalue=55 alpha_A_norm=3 alpha_A_scalar=25 alpha_A_image=",da,
    " alpha_B_norm=553 alpha_B_scalar=0 alpha_B_image=",db);
  print("nonidentity_divisibility_admitted_A=78 nonidentity_divisibility_admitted_B=0",
    " point_action_checks=158");
};
check();print("complete item8 CM divisibility control");
