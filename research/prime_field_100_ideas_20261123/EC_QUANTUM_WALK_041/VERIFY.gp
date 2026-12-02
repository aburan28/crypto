\\ Independent exact-rational state-vector replay and EC oracle check.
p=1009; E=ellinit([0,0,0,1,14],p); Q=[Mod(0,p),Mod(425,p)];
T0=[[Mod(4,p),Mod(456,p)],[Mod(10,p),Mod(32,p)],[Mod(29,p),Mod(35,p)]];
T1=[[Mod(5,p),Mod(12,p)],[Mod(10,p),Mod(32,p)],[Mod(25,p),Mod(23,p)]];
marked(i)={
  my(T=if(i<8,T0,T1),R=[0]);
  for(j=0,2,R=elladd(E,R,if(bittest(i,j),ellneg(E,T[j+1]),T[j+1])));
  return(R==Q);
};
verify()={
  my(marks=vector(16,i,marked(i-1)),state=vector(64,i,1/8),alive=vector(16,i,1/16),cs=0);
  for(j=1,3,if(!ellisoncurve(E,T0[j])||!ellisoncurve(E,T1[j]),error("candidate off curve")));
  if(!ellisoncurve(E,Q),error("target off curve"));
  if(vecsum(marks)!=2||!marks[6]||!marks[15],error("marked masks"));
  for(x=0,15,if(marks[x+1],cs+=alive[x+1];alive[x+1]=0));
  for(t=0,12,
    if(t>0,
      my(next_alive=vector(16,i,0));
      for(x=0,15,for(d=0,3,
        my(y=if(bittest(x,d),x-2^d,x+2^d));
        next_alive[y+1]+=alive[x+1]/4;
      ));
      for(x=0,15,if(marks[x+1],cs+=next_alive[x+1];next_alive[x+1]=0));
      alive=next_alive;
    );
    my(prob=0,norm=0);
    for(i=1,64,norm+=state[i]^2);
    for(x=0,15,if(marks[x+1],for(d=0,3,prob+=state[4*x+d+1]^2)));
    if(norm!=1,error("unitary norm"));
    print("step=",t," walk_success=",prob," classical_walk_checked=",cs," norm=",norm);
    if(t<12,
      my(next_state=vector(64,i,0));
      for(x=0,15,
        my(mean=0);
        for(d=0,3,mean+=state[4*x+d+1]/4);
        for(d=0,3,
          my(y=if(bittest(x,d),x-2^d,x+2^d));
          next_state[4*y+d+1]=if(marks[x+1],-state[4*x+d+1],2*mean-state[4*x+d+1]);
        );
      );
      state=next_state;
    );
  );
  print("complete independent EC #41 rational walk replay");
};
verify();
