\\ Exhaustive F5/F25 finite-extension and B3 abelian-image controls.
frob5(P)={if(#P==1,[0],[P[1]^5,P[2]^5])};
control()={
  my(e5=ellinit([0,0,0,1,1],5),poly=ffinit(5,2),alpha, e25, pts5,pts25,elts,braid=0,diagonal=0,image=[],kernel=[]);
  alpha=ffgen(poly,'alpha);
  e25=ellinit([0,0,0,1,1],alpha);
  pts5=[[0]];
  for(x=0,4,for(y=0,4,
    if(ellisoncurve(e5,[x,y]),pts5=concat(pts5,[[Mod(x,5),Mod(y,5)]]))
  ));
  if(#pts5!=9||ellcard(e5)!=9,error("F5 group order mismatch"));
  elts=vector(25,i,((i-1)%5)+floor((i-1)/5)*alpha);
  pts25=[[0]];
  for(i=1,25,for(j=1,25,
    if(ellisoncurve(e25,[elts[i],elts[j]]),pts25=concat(pts25,[[elts[i],elts[j]]]))
  ));
  if(#pts25!=27||ellcard(e25)!=27,error("F25 group order mismatch"));
  for(i=1,#pts25,
    my(P=pts25[i],FP=frob5(P),trace,delta);
    trace=elladd(e25,P,FP);
    delta=ellsub(e25,FP,P);
    if(trace==[0],kernel=concat(kernel,[P]));
    image=concat(image,[delta]);
  );
  image=Set(image);kernel=Set(kernel);
  if(image!=kernel,error("quadratic cocycle kernel/image mismatch"));
  print("item10 F5_points=",#pts5," F25_points=",#pts25," trace_kernel=",#kernel," frobenius_difference_image=",#image," quotient_classes=1");
  for(i=1,#pts5,for(j=1,#pts5,
    my(a=pts5[i],b=pts5[j],lhs,rhs);
    lhs=elladd(e5,elladd(e5,a,b),a);
    rhs=elladd(e5,elladd(e5,b,a),b);
    if(lhs==rhs,braid++);
    if(a==b,diagonal++);
    if((lhs==rhs)!=(a==b),error("B3 relation image not diagonal"));
  ));
  if(braid!=9||diagonal!=9,error("B3 pair count mismatch"));
  print("item18 ordered_pairs=",#pts5^2," braid_satisfying=",braid," equal_generator_images=",diagonal);
  print("complete finite-field torsor and braid controls");
};
control();
