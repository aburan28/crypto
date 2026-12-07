\\ gp -q -s 4G gp/run_cm_structure.gp   (from the study directory)
read("gp/lib.gp"); read("gp/params.gp"); read("gp/factor_hints.gp"); read("gp/cm_structure.gp");
{
RES = List();
listput(RES, ["_meta", JO(["pari", strjoin(apply(x -> Str(x), version()[1..3]), ".")], ["seed", SEED],
                         ["script", "gp/cm_structure.gp"], ["inputs", ["gp/params.gp", "gp/factor_hints.gp"]])]);
listput(RES, ["redei_control", redei_control(400)]);
print("redei control: ", J(RES[2][2]));
for (i = 1, #CURVES, my(r = analyse(CURVES[i])); listput(RES, [CURVES[i][1], r]);
     print(CURVES[i][1], ": f_pi=", getk(r, "f_pi"), " End=", getk(r, "End"), " seconds=", getk(r, "seconds")));
writejson("outputs/cm_structure.json", RES);
quit;
}
