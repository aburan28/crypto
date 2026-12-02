\\ Frozen group-wide x-coordinate character screen for EC100 item 16.
p=1019;r=17;E=ellinit([Mod(1,p),Mod(0,p)]);K=[Mod(0,p),Mod(0,p)];
P=[Mod(4,p),Mod(219,p)];
if(ellcard(E)!=1020 || ellorder(E,K)!=2 || ellorder(E,P)!=85,error("source anchors"));
G=ellmul(E,P,5);
if(ellorder(E,G)!=r,error("source subgroup"));
iso=ellisogeny(E,K);E2=ellinit(iso[1]);f=iso[2][1];g=iso[2][2];h=iso[2][3];
if(ellcard(E2)!=1020,error("codomain order"));
mappt(T)={my(u,v,d);if(T==[0],return([0]));u=subst(f,x,T[1]);v=subst(subst(g,x,T[1]),y,T[2]);d=subst(h,x,T[1]);if(d==0,error("map pole"));[u/d^2,v/d^3]};
H=mappt(G);
if(!ellisoncurve(E2,H) || ellorder(E2,H)!=r,error("image subgroup"));
check_all()={my(spts=vector(r-1),ipts=vector(r-1),cpts=vector(r-1),xs=vector(r-1),
  pairs=0,equalities=0,failures=0,firstfail=0,s,lhs,rhs);
  for(k=1,r-1,
    spts[k]=ellmul(E,G,k);ipts[k]=mappt(spts[k]);cpts[k]=ellmul(E2,H,k);
    if(ipts[k]!=cpts[k],error("independent image scalar mismatch"));
    xs[k]=lift(ipts[k][1]);if(xs[k]==0,error("zero image x"));
  );
  for(a=1,r-1,for(b=1,r-1,
    s=(a+b)%r;
    if(s!=0,
      if(mappt(elladd(E,spts[a],spts[b]))!=elladd(E2,ipts[a],ipts[b]),error("path additivity"));
      pairs++;lhs=xs[s];rhs=(xs[a]*xs[b])%p;
      if(lhs==rhs,equalities++,failures++;if(firstfail==0,firstfail=[a,b,lhs,rhs]));
    );
  ));
  if(pairs!=240 || equalities+failures!=pairs || failures==0,error("pair-count guard"));
  print("curve_p=",p," source_order=",ellcard(E)," image_order=",ellcard(E2),
    " subgroup_order=",r," source_generator=",G," image_generator=",H);
  print("image_x_by_scalar=",xs," all_rational_map_images_equal_codomain_multiples=true");
  print("ordered_nonzero_sum_pairs=",pairs," coordinate_product_equalities=",equalities,
    " coordinate_product_failures=",failures," first_failure=",firstfail,
    " all_path_additivity_checks=true");
};
check_all();print("complete item16 coordinate character screen");
