LoadPackage("qpa");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Koszul_Cohomology_Calculator/GradingsForKoszulCohomology.g");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Koszul_Cohomology_Calculator/KoszulComplexByRels.g");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Kodaira-Spencer Map/KodairaSpencerMap.g");
kQ:= FreeKAlgebraNoGeneratorNames(CF(4), 4, "x");
rels:= [
  ((1)*E(4)^0)*kQ.x1*kQ.x2+((-15/13)*E(4)^1)*kQ.x3*kQ.x4,
  ((1)*E(4)^0)*kQ.x1*kQ.x3+((10)*E(4)^0)*kQ.x2*kQ.x4,
  ((1)*E(4)^0)*kQ.x1*kQ.x4+((-1)*E(4)^1)*kQ.x4*kQ.x1,
  ((1)*E(4)^0)*kQ.x2*kQ.x1+((375/13)*E(4)^1)*kQ.x4*kQ.x3,
  ((1)*E(4)^0)*kQ.x2*kQ.x2+((-3/26)*E(4)^0)*kQ.x3*kQ.x3,
  ((1)*E(4)^0)*kQ.x3*kQ.x1+((250)*E(4)^0)*kQ.x4*kQ.x2
];
A:= GBQuotient(kQ, rels);
BreakOnError:= false;
Retry:= function(f, args)
  local r, k;
  for k in [1..3] do
    r:= CALL_WITH_CATCH(f, args);
    if r[1] = true and Length(r) > 1 then return r[2]; fi;
  od;
  Error("gave up");
end;
maps:= Retry(GradedKoszulCohomologyMapsByRels, [A, kQ, rels, 2, 0]);
ker:= Retry(Kernel, [maps[1]]);
im:= Retry(Image, [maps[2]]);
Print("GAPHH2 st074_220110_5 ", Dimension(ker) - Dimension(im), " (ker ", Dimension(ker), ", im ", Dimension(im), ")\n");
QUIT;
