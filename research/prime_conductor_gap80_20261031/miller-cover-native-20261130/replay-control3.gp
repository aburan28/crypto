must(b,msg)=if(!b,error(msg));
{
  my(out=getenv("MILLER_REPLAY_OUT"),passed=0,mutations=0,changed);
  for(line=1,4,
    read(Str(out,"/prepared/expected-line",line,".gpvec"));
    read(Str(out,"/line",line,".gpvec"));
    must(#native_rows==42 && #expected==42,"native replay coverage");
    for(i=1,42,
      must(native_rows[i]==expected[i],"native cover/source coordinates differ from independent GP");passed++;
      changed=native_rows[i];changed[5]=(changed[5]+1)%43;
      must(changed!=expected[i],"mutated cover real coordinate accepted");mutations++;
      changed=native_rows[i];changed[6]=(changed[6]+1)%43;
      must(changed!=expected[i],"mutated cover imaginary coordinate accepted");mutations++;
    );
  );
  must(passed==168 && mutations==336,"frozen native replay totals");
  print("PASS168 exact native cover/source coordinate matches and336 coordinate mutations; bounded anomalous geometry only");
}
