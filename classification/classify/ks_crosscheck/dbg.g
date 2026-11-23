LoadPackage("qpa");
Read("/home/cingalls/external_repos/invariants-of-regular-algebras/KoszulCohomologyAndKodairaSpencerMap - GAPCode/CodeFiles/Koszul_Cohomology_Calculator/GradingsForKoszulCohomology.g");
kQ:= FreeKAlgebraNoGeneratorNames(CF(3), 4, "x");
Print(kQ.x1*kQ.x2, "\n");
Print(E(3)*kQ.x1, "\n");
Print((2/3)*kQ.x1*kQ.x2, "\n");
QUIT;
