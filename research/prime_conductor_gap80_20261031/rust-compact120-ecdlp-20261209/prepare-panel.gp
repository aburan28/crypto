\\ All mathematical target preparation is GP; JSON encoder only copies literals.
must(b,msg)=if(!b,error(msg));
dvec(v)={my(s="[");for(i=1,#v,s=Str(s,if(i>1,",",""),"\"",lift(v[i]),"\""));Str(s,"]")};
pvec(v)={my(s="[");for(i=1,#v,s=Str(s,if(i>1,",",""),dvec(v[i])));Str(s,"]")};
phi_coords(E,P,ell,d,K,program,p)={
 my(R=ellmul(E,P,ell),X=R[1]/d,C=R[2]/d^2,s=Mod(z,Mod(1,p)*(z^2-lift(d))),fa=1,L,n,e,k,Z);
 for(j=1,#program,L=program[j];if(L[1],fa=fa^2);
  if(L[2]==0,fa*=X-Mod(L[5],p),must(X!=Mod(L[5],p),"finite denominator");fa*=(Mod(L[3],p)*X+Mod(L[4],p)-s*C)/(X-Mod(L[5],p))));
 n=-(X-K[1]);must(n!=0&&fa!=0&&fa*fa^p==n^ell,"norm input");e=lift(Mod(ell,p+1)^(-1));k=(ell*e-1)/(p+1);Z=fa^e/n^k;
 must(Z^ell==fa&&Z*Z^p==n,"canonical prepared root/norm");
 lift([X,C,polcoef(lift(Z),0),polcoef(lift(Z),1)])
};
{
 iferr(
 my(field=getenv("PANEL_FIELD_INPUT"),out=getenv("PANEL_OUT"),v=read(Str(field,"/source/candidate-audit.gpvec")),answers=eval(strjoin(readstr(getenv("PANEL_ANSWERS")),"")));
 read(getenv("PANEL_BASE_EXPECTED"));read(Str(field,"/native-audit.gpvec"));
 my(p=v[1],ell=v[2],q=v[3],N=v[4],E=ellinit(Mod(1,p)*v[7],p),d=Mod(2,p),K=Mod(1,p)*v[8],G=Mod(1,p)*v[11],RG=ellmul(E,G,ell),CG=phi_coords(E,G,ell,d,K,native_program,p),Pvec=List(),Cvec=List(),Rvec=List());
 must(ell==1329227995784915872903164452570400763&&q==2489023279&&p==8834235323891921647907945782130947086725891558945145934076389459584510083,"exact120 instance binding");
 must(#answers==32&&#Set(answers)==32&&CG==native_rows[1][3..6]&&lift(G)==native_rows[1][1..2],"fixed generator and known-answer cohort binding");
 for(i=1,32,
  must(answers[i]>0&&answers[i]<q,"known-answer range");
  my(P=ellmul(E,G,answers[i]),R=ellmul(E,RG,answers[i]),CP=phi_coords(E,P,ell,d,K,native_program,p));
  must(P!=[0]&&R!=[0]&&ellmul(E,P,ell)==R&&ellmul(E,P,q)==[0],"matched target subgroup/projection");
  must(lift([d*Mod(CP[1],p),d^2*Mod(CP[2],p)])==lift(R),"prepared compact projection");
  listput(Pvec,lift(P));listput(Cvec,CP);listput(Rvec,lift(R));
 );
 my(c=lift([p,ell,2,v[7],v[6],v[8],q,N,native_program]));
 compact_cases[65]=concat(c,[concat([[0]],Vec(Cvec)),concat([[0]],Vec(Rvec))]);
 write(Str(out,"/expected.gpvec"),"compact_cases=",compact_cases,";");
 write(Str(out,"/compact-context.gpvec"),c);
 write(Str(out,"/coordinates.json"),Str("{\"source_generator\":",dvec(G),",\"projected_generator\":",dvec(RG),",\"compact_generator\":",dvec(CG),",\"source_targets\":",pvec(Vec(Pvec)),",\"compact_targets\":",pvec(Vec(Cvec)),",\"projected_targets\":",pvec(Vec(Rvec)),"}"));
 print("PASS GP prepared32 fixed-answer source/compact/projected targets;65-case native/independent qualification remains pending");
 ,failure,print(failure);quit(2));
}
quit(0);
