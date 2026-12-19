setrand(1);
{
for(mask=0,15,
  n=257;
  for(j=1,4,p=[17,41,89,113][j];if(#polrootsmod(x^3+x+9,p)||p%8!=1,quit(1));if(bittest(mask,j-1),n*=p));
  r=ellrank(ellinit([n^2,9*n^3]));
  if(r[2]+r[3]!=0,quit(1))
)
}
print("All 16 inert augmentations of 257 have zero 2-Selmer dimension");
