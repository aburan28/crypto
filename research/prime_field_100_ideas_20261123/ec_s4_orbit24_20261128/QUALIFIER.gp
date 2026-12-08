\\ Independent accepted-row and full scalar-row-set replay, item 24 quotient.
p=1031;r=1061;B=16;X='X;Y='Y;W='W;T='T;
E=ellinit([Mod(1,p),Mod(17,p)]);G=[Mod(100,p),Mod(410,p)];Q=[Mod(32,p),Mod(160,p)];
if(ellcard(E)!=r || ellorder(E,G)!=r || ellorder(E,Q)!=r,error("qualifier curve guard"));
s3q(u,v,z)=(u-v)^2*z^2-2*((u+v)*(u*v+Mod(1,p))+2*Mod(17,p))*z+(u*v-Mod(1,p))^2-4*Mod(17,p)*(u+v);
build_base()={my(n=0,xx=1,q);fb=vector(B);fbx=vector(B);while(n<B && xx<p,q=Mod(xx^3+xx+17,p);if(issquare(q),n++;fb[n]=[Mod(xx,p),sqrt(q)];fbx[n]=xx);xx++);if(n!=B || fbx[B]!=30,error("qualifier base guard"))};
build_base();
row_for(i,j,k,m,b)={my(v=vector(B+1,h,0));v[i]+=if(m%2,-1,1);v[j]+=if((m\2)%2,-1,1);v[k]+=if((m\4)%2,-1,1);v[B+1]=-b;v};
rankrows(V)={my(M);M=matrix(#V,B+1,ii,jj,Mod(V[ii][jj],r));matrank(M)};
verify_file(path)={my(lines=readstr(path),V=List(),C=List(),accepted=List(),count=0,head=0,solLine=0,summary=0,rho=0,parts,t,a0,b0,i,j,k,m,R,S4v,P1,P2,P3,Psum,row,A,Yrhs,Sol,d);
  for(h=1,#lines,
    parts=strsplit(lines[h],"=");
    if(#parts>=2 && parts[1]=="header p",head++);
    if(#parts>=2 && parts[1]=="rel",
      t=eval(parts[2]);if(#t!=6,error("qualifier row width"));
      a0=t[1];b0=t[2];i=t[3];j=t[4];k=t[5];m=t[6];
      if(a0<0 || a0>64 || b0<0 || b0>1 || i<1 || i>B || j<1 || j>B || k<1 || k>B || m<0 || m>7,error("qualifier row range"));
      R=elladd(E,ellmul(E,G,a0),ellmul(E,Q,b0));if(R==[0],error("qualifier infinity"));
      P1=if(m%2,ellsub(E,[0],fb[i]),fb[i]);P2=if((m\2)%2,ellsub(E,[0],fb[j]),fb[j]);P3=if((m\4)%2,ellsub(E,[0],fb[k]),fb[k]);
      Psum=elladd(E,elladd(E,P1,P2),P3);if(Psum!=R,error("qualifier point relation"));
      S4v=polresultant(s3q(X,Y,T),s3q(T,W,R[1]),T);
      if(subst(subst(subst(S4v,X,fbx[i]),Y,fbx[j]),W,fbx[k])!=0,error("qualifier S4 relation"));
      row=row_for(i,j,k,m,b0);listput(~V,row);listput(~C,a0);listput(~accepted,t);count++;
    );
    if(#parts>=2 && parts[1]=="ic_solution target_log",solLine++);
    if(#parts>=2 && parts[1]=="ic_summary phase0_rank",summary++);
    if(#parts>=2 && parts[1]=="rho_summary collision",rho++);
  );
  if(count!=17 || solLine!=1 || summary!=1 || rho!=1,error("qualifier line count/sentinel"));
  V=Vec(V);C=Vec(C);if(rankrows(V)!=17,error("qualifier rank"));
  A=matrix(#V,B+1,ii,jj,Mod(V[ii][jj],r));Yrhs=vector(#C,ii,Mod(C[ii],r))~;Sol=matsolve(A,Yrhs);
  if(A*Sol!=Yrhs,error("qualifier linear residual"));
  d=lift(Sol[B+1]);if(ellmul(E,G,d)!=Q,error("qualifier recovered target"));
  for(i=1,B,if(ellmul(E,G,lift(Sol[i]))!=fb[i],error("qualifier base log")));
  print("qualifier file=",path," accepted_rows=",count," exact_group_and_S4_rows=",count," rank=",rankrows(V)," target_log=",d," all_base_logs_verified=true");
  [Vec(accepted),d]
};
pointlog(P)={my(k=0);while(k<r,k++;if(ellmul(E,G,k)==P,return(k)));error("base point scalar anchor")};
scalar_sum(logs,i,j,k,m)=lift(Mod(if(m%2,-logs[i],logs[i])+if((m\2)%2,-logs[j],logs[j])+if((m\4)%2,-logs[k],logs[k]),r));
check_full_sets(d)={my(logs=vector(B,i,pointlog(fb[i])),aa=[1,2,3,4,5,6,7,8,0],bb=[0,0,0,0,0,0,0,0,1],
  full,quotient,s,target,fs,qs,distinct=0);
  for(h=1,9,
    target=(aa[h]+bb[h]*d)%r;full=List();quotient=List();
    for(i=1,B,for(j=1,B,for(k=1,B,for(m=0,7,
      if(scalar_sum(logs,i,j,k,m)==target,listput(~full,Str(row_for(i,j,k,m,bb[h]))));
    ))));
    for(i=1,B,for(j=i,B,for(k=j,B,for(m=0,3,
      s=scalar_sum(logs,i,j,k,m);
      if(s==target,listput(~quotient,Str(row_for(i,j,k,m,bb[h]))));
      if(s==(r-target)%r,listput(~quotient,Str(row_for(i,j,k,7-m,bb[h]))));
    ))));
    fs=Set(Vec(full));qs=Set(Vec(quotient));
    if(fs!=qs,error("full scalar relation-row set mismatch"));
    distinct+=#fs;
    print("scalar_set a=",aa[h]," b=",bb[h]," distinct_rows=",#fs," equal=true");
  );
  print("scalar_full_set_targets=9 total_per_target_distinct_rows=",distinct," all_equal=true");
};
run()={my(a=verify_file("research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/BASELINE.stdout.txt"),
  b=verify_file("research/prime_field_100_ideas_20261123/ec_s4_orbit24_20261128/QUOTIENT.stdout.txt"));
  if(a[1]!=b[1] || a[2]!=b[2],error("accepted rows or target log mismatch"));
  check_full_sets(a[2]);
  print("accepted_rows_identical=true target_log_equal=true");
};
run();print("complete independent S4 orbit quotient replay");
