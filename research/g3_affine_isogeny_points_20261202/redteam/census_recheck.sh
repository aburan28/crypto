#!/bin/sh
# Red-team recomputation of the frozen census tallies from the raw rows (jq + awk, no Python).
# Usage: sh census_recheck.sh <path to research/g3_affine_isogeny_points_20261202>
# Re-derives, per row: nJ from N1..N3 (Newton + functional equation), primality of nJ, c = f(t) mod p, the label
# chi_p(-1)*chi_p(c)*chi_p(val), absence of rational roots and duplicates; then tallies and the Wilson intervals.
set -e
ST=${1:?study dir}
T=$(mktemp -d)
for panel in main aa; do
  jq -r '[.p,.curve,.draw,.nJ,.N[0],.N[1],.N[2],.t,.c,(.f|map(tostring)|join(",")),
          .kernels[0].label,.kernels[0].val,.kernels[0].aa,.kernels[1].label,.kernels[1].val,.kernels[1].aa]|@tsv' \
     "$ST/data/census_$panel.jsonl" > "$T/$panel.tsv"
done
cat > "$T/chk.awk" <<'AWK'
function pw(b,e,m,   r){r=1;b=b%m;while(e>0){if(e%2==1)r=(r*b)%m;b=(b*b)%m;e=int(e/2)};return r}
function leg(a,p,   x){a=((a%p)+p)%p;if(a==0)return 0;x=pw(a,(p-1)/2,p);return (x==1)?1:-1}
function isprime(n,  d){if(n<2)return 0;if(n%2==0)return n==2;for(d=3;d*d<=n;d+=2)if(n%d==0)return 0;return 1}
function horner(fs,x,p,  n,a,i,v){n=split(fs,a,",");v=0;for(i=n;i>=1;i--)v=(v*x+a[i])%p;return v}
BEGIN{FS="\t"}
{ p=$1; nrow++;
  s1=p+1-$5; s2=p*p+1-$6; s3=p*p*p+1-$7;
  e1=s1; e2=(s1*s1-s2)/2; e3=(s1*s1*s1-3*s1*s2+2*s3)/6;
  oj=1-e1+e2-e3+p*e2-p*p*e1+p*p*p; if(oj!=$4) badnJ++; if(!isprime($4)) notprime++;
  if(horner($10,$8,p)!=$9) badc++;
  n=split($10,a,","); if(n!=8||a[8]!=1) badshape++;
  hasroot=0; for(x=0;x<p;x++) if(horner($10,x,p)==0) hasroot=1; if(hasroot) rootrows++;
  key=p":"$10; if(key in seen) dup++; seen[key]=1;
  for(k=0;k<2;k++){ lab=(k==0)?$11:$14; val=(k==0)?$12:$15; aa=(k==0)?$13:$16;
    if(val==0) rl="degenerate"; else rl=(leg(-1,p)*leg($9,p)*leg(val,p)==1)?"jac":"twist";
    if(rl!=lab) badlabel++; if(aa!="true") aafail++; tot[lab]++; }
  pair[$11","$14]++; if($11=="twist"&&$14=="twist") tt++;
}
END{ print "rows",nrow,"badnJ",badnJ+0,"notprime",notprime+0,"badc",badc+0,"badshape",badshape+0,"rootrows",rootrows+0,"dup",dup+0,"badlabel",badlabel+0,"aafail",aafail+0;
  print "labels: jac",tot["jac"],"twist",tot["twist"],"degenerate",tot["degenerate"];
  for(k in pair) print "pair",k,pair[k]; print "both-twist curves",tt }
AWK
echo "== main panel"; awk -f "$T/chk.awk" "$T/main.tsv" | sort
echo "== A/A panel";  awk -f "$T/chk.awk" "$T/aa.tsv" | sort
cat > "$T/stats.awk" <<'AWK'
function wil(k,n,  z,ph,den,c,h){z=1.959963984540054;ph=k/n;den=1+z*z/n;c=(ph+z*z/(2*n))/den;h=z*sqrt(ph*(1-ph)/n+z*z/(4*n*n))/den;return sprintf("%.4f [%.3f, %.3f]",ph,c-h,c+h)}
function z2(k1,n1,k2,n2,  p1,p2,pp,se){p1=k1/n1;p2=k2/n2;pp=(k1+k2)/(n1+n2);se=sqrt(pp*(1-pp)*(1/n1+1/n2));return (p1-p2)/se}
BEGIN{
 print "earlier r 803/1556 =",wil(803,1556); print "earlier at-least-one 606/800 =",wil(606,800);
 print "census r 977/1973 =",wil(977,1973); print "census at-least-one 736/1000 =",wil(736,1000);
 print "census kappa=+1 at-least-one 740/1000 =",wil(740,1000); print "census agreement 493/973 =",wil(493,973);
 print "A/A main r 209/392 =",wil(209,392); print "A/A aa r 92/199 =",wil(92,199);
 n=split("101 108 100 105 79 85 96 101 104 98",J," "); split("94 89 97 93 118 112 102 98 93 100",T," "); split("53 59 61 67 71 73 79 83 89 97",P," ");
 for(i=1;i<=n;i++){tj+=J[i];tt+=T[i]} rh=tj/(tj+tt); chi=0;
 for(i=1;i<=n;i++){ni=J[i]+T[i]; chi+=(J[i]-ni*rh)^2/(ni*rh*(1-rh))}
 printf("heterogeneity chi-square over 10 primes (r-hat %.4f): %.2f on 9 df\n",rh,chi);
 for(i=1;i<=n;i++){ if(P[i]%4==1){j1+=J[i];t1+=T[i]} else {j3+=J[i];t3+=T[i]} }
 printf("p=1 mod 4: r=%s ; p=3 mod 4 (kappa=chi(-1)): r=%s ; p=3 mod 4 under kappa=+1: r=%s\n",wil(j1,j1+t1),wil(j3,j3+t3),wil(t3,j3+t3));
 printf("z earlier-vs-census: r %.2f ; at-least-one %.2f ; degenerate 44/1600 vs 27/2000 %.2f\n",z2(803,1556,977,1973),z2(606,800,736,1000),z2(44,1600,27,2000));
 d=27/2000; pj=(1-d)/2; printf("fair-coin null with the observed degenerate rate: P(at least one jac) = %.4f (observed 0.736; plain 0.75)\n",1-(1-pj)^2);
 pa=493/973; printf("agreement %.4f ; implied label correlation 2*agree-1 = %.3f +- %.3f\n",pa,2*pa-1,2*1.96*sqrt(0.25/973));
}
AWK
awk -f "$T/stats.awk"
rm -rf "$T"
