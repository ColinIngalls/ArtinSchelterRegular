-- OreExt A1(a,b,c,d) vs A2(a,b,c,d) at the SAME parameter values.
load "isolib.m2";
setRandomSeed 1;
torus = {{0},{1},{2},{3}}; gl4 = {{0,1,2,3}};
for t from 1 to 3 do (
    v := apply(4, i -> random kk);
    pr'("point " | toString v);
    R1 := relOreExtTypeA1 toSequence v;
    -- positive control: A2(v) vs A1(L v, d), L from ANSWERS (A = c+b+pa, B = c+pb+a, C = c-(p+1)(a+b))
    (a,b,c,d) := toSequence v;
    Lv := {c+b+p*a, c+p*b+a, c-(p+1)*(a+b), d};
    (S, I) := isoIdeal(relOreExtTypeA2 toSequence v, relOreExtTypeA1, Lv, 0, torus); report("  control A2(v) ~ A1(Lv), torus", S, I);
    (S, I) = isoIdeal(R1, relOreExtTypeA2, v, 0, torus); report("  A1(v) ~ A2(v), torus", S, I);
    (S, I) = isoIdeal(R1, relOreExtTypeA1, v, 0, torus); report("  control A1(v) ~ A1(v), torus", S, I);
    (S, I) = isoIdeal(R1, relOreExtTypeA2, v, 0, gl4); report("  A1(v) ~ A2(v), full GL4", S, I);
    (S, I) = isoIdeal(R1, relOreExtTypeA3, v, 0, gl4); report("  A1(v) ~ A3(v), full GL4", S, I);
    );
