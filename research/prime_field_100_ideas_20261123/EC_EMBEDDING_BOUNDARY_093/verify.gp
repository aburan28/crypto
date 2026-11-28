\\ Independent PARI/GP cardinality and multiplicative order checker.
rows = [[43,1,0,44,11], [10007,3,6,10039,10039], [40009,1,12,39901,39901]];
for(i=1,#rows,
  p=rows[i][1]; a=rows[i][2]; b=rows[i][3]; n=rows[i][4]; r=rows[i][5];
  if(!isprime(p) || !isprime(r), error("nonprime input"));
  E=ellinit([0,0,0,a,b],p);
  actual=ellcard(E);
  if(actual!=n || n%r!=0, error("curve order mismatch"));
  k=znorder(Mod(p,r));
  if(Mod(p,r)^k != 1, error("order power mismatch"));
  bits=logint(p^k,2)+1;
  print(Str("p=",p," curve_order=",actual," r=",r," k=",k," field_bits=",bits," independent=true"));
);
print("INDEPENDENT_EMBEDDING_OK=1");
