\\ Independent EC and normalized-QUBO control; single-line loop avoids GP file parser ambiguity.
E=ellinit([0,0,0,1,6],7);
G=[Mod(1,7),Mod(1,7)]; F1=[Mod(2,7),Mod(3,7)]; Q=[Mod(3,7),Mod(1,7)];
if(ellcard(E)!=11,error("group order"));
if(ellmul(E,G,9)!=F1,error("F1 point"));
if(ellmul(E,G,5)!=Q,error("Q point"));
if(ellmul(E,Q,2)!=elladd(E,G,F1),error("first relation"));
if(ellmul(E,Q,7)!=ellmul(E,G,2),error("second relation"));
energy(u,v,z1,z2)=(u-2*v+1-11*(z1-2))^2+(-7*v+2-11*(z2-6))^2;
zeros=0; second=10^9;
for(u=0,10,for(v=0,10,for(z1=0,3,for(z2=0,7,{h=energy(u,v,z1,z2);if(h==0,zeros++);if(h==0 && [u,v,z1,z2]!=[9,5,2,3],error("unexpected zero"));if(h>0,second=min(second,h))}))));
if(zeros!=1,error("zero count"));
print("EC_VERIFY_OK group_order=11 F1_log=9 Q_log=5 source_rows=2 kernel=[9,5,1]");
print("QUBO_VERIFY_OK valid_states=3872 zero_states=1 smallest_positive_energy=",second);
