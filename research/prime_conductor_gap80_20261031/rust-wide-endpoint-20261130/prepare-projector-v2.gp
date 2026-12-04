modpoint(P,p)=if(P==[0],[0],Mod(1,p)*P);
must(b,msg)=if(!b,error(msg));
quoted(v)=Str("\"",v,"\"");
pointjson(P)=if(P==[0],"null",Str("[",quoted(lift(P[1])),",",quoted(lift(P[2])),"]"));
{
 iferr(
 my(out=getenv("WIDE_PROJECT_OUT"),v44=read("/workspace/recovery-tools/conductor44-runs/generate-a/raw/candidate-audit.gpvec"),v80=read("/workspace/recovery-tools/miller-cover-runs/compact80-a/source/candidate-audit.gpvec"));
 my(E44=ellinit(Mod(1,v44[1])*v44[7],v44[1]),C44=ellinit(Mod(1,v44[1])*[648955308813552273467187748,452834410852380289272473370],v44[1]));
 my(models=[
 ["finite41",223,74,122,205,41,[119,198]],
 ["source44",v44[1],v44[7][1],v44[7][2],v44[4],v44[3],v44[11]],
 ["target44",v44[1],C44.a4,C44.a6,v44[4],v44[3],[132731820917892899866329325,429907950202974248310997858]],
 ["source80",v80[1],v80[7][1],v80[7][2],v80[4],v80[3],v80[11]]
 ],cert=List(),js="{\"schema\":\"conductor.wide-projector-fixture/v1\",\"models\":[",total=0,cohorts=0);
 for(mi=1,4,
  my(v=models[mi],tag=v[1],p=v[2],a=Mod(v[3],p),b=Mod(v[4],p),N=v[5],q=v[6],G=Mod(1,p)*v[7],E=ellinit([a,b],p),points=List([[0]]),scalars,h,xv,yy,rhs,limit,modeljs);
  must(isprime(p)&&isprime(q)&&E.disc!=0&&ellcard(E)==N&&N%q==0,"independent source field/order");
  must(G!=[0]&&ellisoncurve(E,G)&&ellmul(E,G,q)==[0],"declared q generator");
  h=N/q;
  scalars=[0,1,2,17,h,2^64+1,2^128+1,2^192+1,h+(2^60+1)*N,h+(2^90+1)*N];
  for(i=1,#scalars,must(exponent(max(1,scalars[i]))+1<=256,"bounded scalar width"));
  limit=if(mi==1,N-1,32);
  for(xx=0,p-1,
   xv=Mod(xx,p);rhs=xv^3+a*xv+b;
   if(issquare(rhs),yy=sqrt(rhs);listput(points,lift([xv,yy]));if(yy!=0 && #points<=limit,listput(points,lift([xv,-yy]))));
   if(#points==limit+1,break);
  );
  must(#points==limit+1,"fixed ambient point panel including identity");
  if(mi==1,must(#points==205,"complete finite group enumeration"));
  for(i=1,#points,must(points[i]==[0]||ellisoncurve(E,modpoint(points[i],p)),"ambient membership"));
  listput(cert,[p,lift(a),lift(b),N,q,lift(G),Vec(points),scalars]);
  modeljs=Str("{\"tag\":\"",tag,"\",\"parameters\":[",quoted(p),",",quoted(lift(a)),",",quoted(lift(b)),",",quoted(N),",",quoted(lift(G[1])),",",quoted(lift(G[2])),"],\"r\":",q,",\"cofactor_scalar_index\":4,\"points\":[");
  for(i=1,#points,modeljs=Str(modeljs,if(i>1,",",""),pointjson(points[i])));
  modeljs=Str(modeljs,"],\"scalars\":[");
  for(i=1,#scalars,modeljs=Str(modeljs,if(i>1,",",""),quoted(scalars[i])));
  modeljs=Str(modeljs,"]}");
  js=Str(js,if(mi>1,",",""),modeljs);
  total+=#points*#scalars;cohorts++;
 );
 must(total==3040&&cohorts==4,"frozen projector cohort");
 write(Str(out,"/fixture.json"),js,"]}");
 write(Str(out,"/expected-parameters.gpvec"),Vec(cert));
 print("PASS projector fixture:4models/3fields/3040scalar calls; actual80widecofactor plus high-bit truncation controls; no endpoint measurement");
 ,failure,print(failure);quit(2));
}
quit(0);
