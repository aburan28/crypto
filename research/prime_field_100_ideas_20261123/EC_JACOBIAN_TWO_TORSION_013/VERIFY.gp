\\ Independent finite-field check of the common Weierstrass 2-torsion.
verify()={
  my(p=1619,c=[1211,1265,102,90],x0=95,e1,e2,T,B,W,X,t,G,Q);
  e1=ellinit([0,102,0,520,1198],p);
  e2=ellinit([0,1265,0,478,1153],p);
  if(ellcard(e1)!=1604||ellcard(e2)!=1560,error("quotient orders"));
  if(#polrootsmod(x^3+102*x^2+520*x+1198,p)!=1,error("E1 torsion roots"));
  if(#polrootsmod(x^3+1265*x^2+478*x+1153,p)!=1,error("E2 torsion roots"));
  T=[1131,0];B=[1535,0];G=[416,379];Q=[177,1376];
  if(!ellisoncurve(e1,T)||!ellisoncurve(e2,B),error("torsion point off curve"));
  if(ellmul(e1,T,2)!=[0]||ellmul(e2,B,2)!=[0],error("torsion order"));
  W=Mod(-x0,p);X=W^2;t=1/(W-Mod(x0,p));
  if(c[1]+c[2]*X+c[3]*X^2+c[4]*X^3!=0,error("common branch point off C"));
  if(lift(t)!=1014||lift(t+605)!=0,error("Mumford K support mismatch"));
  if(lift(c[4]*X)!=1131||lift(c[1]/X)!=1535,error("quotient branch image mismatch"));
  for(a=0,400,
    my(R=ellmul(e1,G,a));
    if(ellmul(e1,elladd(e1,R,T),2)!=ellmul(e1,R,2),error("2-torsion translate mismatch",a));
  );
  if(ellmul(e1,G,375)!=Q,error("rho scalar point check"));
  print("unique_E1_2torsion=",T," unique_E2_2torsion=",B," common_C_branch_x=",lift(W)," quintic_t=",lift(t)," K_u_root=1014");
  print("all_401_translates_checked=true doubled_images_equal=true rho_scalar_point_check=true");
};
verify();
