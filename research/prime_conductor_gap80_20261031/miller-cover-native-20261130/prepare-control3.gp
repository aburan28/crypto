\\ Format already checked GP fixture coordinates; no new parameter search.
must(b,msg)=if(!b,error(msg));
quoted(v)=Str("\"",v,"\"");
pointjson(P)=Str("[",quoted(lift(P[1])),",",quoted(lift(P[2])),"]");
{
  my(raw=getenv("MILLER_CONTROL_RAW"),out=getenv("MILLER_PREPARED_OUT"));
  my(receipt=getenv("MILLER_CONTROL_RECEIPT"),selected,L,s,points_json);
  read(Str(raw,"/coordinates.gpvec"));
  must(fixture[1]==43 && fixture[2]==Mod(2,43) && fixture[3]==Mod(27,43) && fixture[4]==Mod(36,43),"unexpected checked fixture");
  must(#rows==168 && #fixture[5]==4,"unexpected checked coverage");
  for(line=1,4,
    selected=List();for(i=1,#rows,if(rows[i][1]==line,listput(selected,rows[i])));
    must(#selected==42,"line coverage");L=fixture[5][line];points_json="[";
    for(i=1,#selected,points_json=Str(points_json,if(i>1,",",""),pointjson(selected[i][2])));
    points_json=Str(points_json,"]");
    s=Str("{\"schema\":\"conductor.miller-coordinate-input/v1\",",
      "\"source_object_uid\":\"cm19-p43-E-22-30\",",
      "\"cover_object_uid\":\"cm19-p43-miller3-line",line,"\",",
      "\"p\":\"43\",\"ell\":\"3\",\"d\":\"2\",",
      "\"source\":[\"22\",\"30\"],\"auxiliary\":[\"27\",\"36\"],",
      "\"kernel\":",pointjson(L),",\"subgroup_order\":\"43\",\"source_group_order\":\"43\",",
      "\"points\":",points_json,",\"external_parameter_certificate\":",quoted(receipt),"}");
    write(Str(out,"/input-line",line,".json"),s);
    write(Str(out,"/expected-line",line,".gpvec"),"expected=",vector(42,i,concat(vector(2,j,lift(selected[i][2][j])),vector(4,j,lift(selected[i][3][j])))),";");
  );
  print("PASS formatted actual checked control into4 coordinate-only inputs and exact GP expectation vectors");
}
