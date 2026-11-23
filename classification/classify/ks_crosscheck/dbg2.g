LoadPackage("qpa");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Koszul_Cohomology_Calculator/GradingsForKoszulCohomology.g");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Koszul_Cohomology_Calculator/KoszulComplexByRels.g");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Kodaira-Spencer Map/KodairaSpencerMap.g");
kQ:= FreeKAlgebraNoGeneratorNames(CF(3), 4, "x");
rels:= [
  ((1)*E(3)^0)*kQ.x1*kQ.x2+((3/725)*E(3)^0)*kQ.x2*kQ.x1+((6/5)*E(3)^0+(6/5)*E(3)^1)*kQ.x3*kQ.x3,
  ((1)*E(3)^0)*kQ.x1*kQ.x3+((26/87)*E(3)^1)*kQ.x3*kQ.x1,
  ((1)*E(3)^0)*kQ.x1*kQ.x4+((25/754)*E(3)^0+(25/754)*E(3)^1)*kQ.x4*kQ.x1,
  ((1)*E(3)^0)*kQ.x2*kQ.x3+((-87/26)*E(3)^0+(-87/26)*E(3)^1)*kQ.x3*kQ.x2,
  ((1)*E(3)^0)*kQ.x2*kQ.x4+((-754/25)*E(3)^1)*kQ.x4*kQ.x2,
  ((1)*E(3)^0)*kQ.x3*kQ.x4+((1)*E(3)^0)*kQ.x4*kQ.x3
];
Print("rels ok\n");
A:= GBQuotient(kQ, rels);
Print("A done\n");
maps:= GradedKoszulCohomologyMapsByRels(A, kQ, rels, 2, 0);
Print("GAPHH2 st008_111111_2 ", Dimension(Kernel(maps[1])) - Dimension(Image(maps[2])), "\n");
QUIT;
