\\ Independent point-level enumeration in original C coordinates; no Rust maps.
verify()={
  my(p=1619,x0=95,f=[90,1111,877,391,832,380],c=[1211,1265,102,90],roots,den,t2,pairs=0,withpoints=0,divs=0,e1=0,e2=0,both=0,nonfibre=0,exden=0,repeated=0);
  roots=vector(p,i,[]);
  for(y=0,p-1, my(z=(y*y)%p); roots[z+1]=concat(roots[z+1],y));
  for(t1=1,p-1,
    den=lift(1+2*x0*Mod(t1,p));
    if(den==0,exden++,
      t2=lift(-Mod(t1,p)/Mod(den,p));
      if(t1==t2,repeated++,
        if(t1<t2,
          my(g1=0,g2=0,Y1,Y2,X1,X2,origy1,origy2,whole1,whole2);
          pairs++;
          for(i=1,6,g1=(g1*t1+f[7-i])%p;g2=(g2*t2+f[7-i])%p);
          if(#roots[g1+1]&&#roots[g2+1],
            withpoints++;
            X1=Mod(x0,p)+1/Mod(t1,p); X2=Mod(x0,p)+1/Mod(t2,p);
            if(X1+X2!=0,error("linear section root implication failed"));
            for(i=1,#roots[g1+1],for(j=1,#roots[g2+1],
              Y1=Mod(roots[g1+1][i],p);Y2=Mod(roots[g2+1][j],p);
              origy1=Y1/Mod(t1,p)^3;origy2=Y2/Mod(t2,p)^3;
              if(origy1^2!=c[1]+c[2]*X1^2+c[3]*X1^4+c[4]*X1^6,error("C point 1 invalid"));
              if(origy2^2!=c[1]+c[2]*X2^2+c[3]*X2^4+c[4]*X2^6,error("C point 2 invalid"));
              whole1=(X1^2==X2^2&&origy1==origy2);
              whole2=(1/X1^2==1/X2^2&&origy1/X1^3==origy2/X2^3);
              divs++;
              if(whole1,e1++);if(whole2,e2++);if(whole1&&whole2,both++);
              if(!whole1&&!whole2,nonfibre++);
            ));
          );
        );
      );
    );
  );
  if(pairs!=808||withpoints!=385||divs!=1540||e1!=770||e2!=770||both!=0||nonfibre!=0||exden!=1||repeated!=1,error("independent count mismatch"));
  print("gp_section root_pairs=",pairs," with_points=",withpoints," divisors=",divs," e1_full=",e1," e2_full=",e2," both=",both," nonfibre=",nonfibre," exceptional_denominator=",exden," repeated_root=",repeated);
  print("all_original_C_points_checked=true all_quotient_fibre_classifications_checked=true");
};
verify();
