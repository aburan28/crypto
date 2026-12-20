setrand(1);
E=ellinit([0,1,1,-2,0]);
r=ellrank(E);
if(E.disc!=389||r[1..3]!=[2,2,0]||#elltors(E)[2]!=0,quit(1));
print("Conductor ",ellglobalred(E)[1]," GP rank bounds and obstruction ",r[1..3]);
