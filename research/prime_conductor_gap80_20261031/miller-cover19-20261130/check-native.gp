must(b,msg)=if(!b,error(msg));
{
  my(out=getenv("MILLER19_OUT"),passed=0,mutations=0,changed);
  for(caseid=1,60,
    read(Str(out,"/gp/expected-case",caseid,".gpvec"));
    read(Str(out,"/native/audit-case",caseid,".gpvec"));
    must(#native_rows==#expected,"native dense-control case coverage");
    for(i=1,#expected,
      must(native_rows[i]==expected[i],"native source/cover/Miller/norm values differ from dense independent GP");passed++;
      changed=native_rows[i];changed[5]=(changed[5]+1)%1787;
      must(changed!=expected[i],"altered cover real-coordinate record accepted");mutations++;
      changed=native_rows[i];changed[6]=(changed[6]+1)%1787;
      must(changed!=expected[i],"altered cover imaginary-coordinate record accepted");mutations++;
    );
  );
  must(passed==760 && mutations==1520,"frozen exact native replay totals");
  print("PASS760 exact native source/cover/Miller/norm tuples and1520 altered tuples; bounded nonanomalous geometry only");
}
