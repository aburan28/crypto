\\ Deterministic public input scan, no relation or target-log oracle.
plist=[40009,40013,40031,40037,40039];found=0;tests=0;st=getabstime();sw=getwalltime();
select_input()={for(t=1,#plist,
 if(!found && isprime(plist[t]),
  p=plist[t];
  for(a=1,12,
   if(!found,
    for(b=1,20,
     if(!found && Mod(4*a^3+27*b^2,p)!=0 && issquare(Mod(b,p)),
      E=ellinit([Mod(a,p),Mod(b,p)]);tests++;n=ellcard(E);
      if(isprime(n),found=1;selected=[p,a,b,n];print("selected p=",p," a=",a," b=",b," order=",n," candidate_curve_tests=",tests," cpu_ms=",getabstime()-st," wall_ms=",getwalltime()-sw))
     )
    )
   )
  )
 )
);};
select_input();
if(!found,error("fixed scan exhausted"));
p=selected[1];a=selected[2];b=selected[3];n=selected[4];E=ellinit([Mod(a,p),Mod(b,p)]);G=[Mod(0,p),sqrt(Mod(b,p))];xx=1;base=List();bx=List();while(#base<16,if(issquare(Mod(xx^3+a*xx+b,p)),listput(~base,[Mod(xx,p),sqrt(Mod(xx^3+a*xx+b,p))]);listput(~bx,xx));xx++);while(!issquare(Mod(xx^3+a*xx+b,p)),xx++);Q=[Mod(xx,p),sqrt(Mod(xx^3+a*xx+b,p))];if(ellorder(E,G)!=n || ellorder(E,Q)!=n,error("order guard"));print("input G=",G," Q=",Q," base_x=",Vec(bx)," target_x=",xx);print("INPUT_OK=1");
