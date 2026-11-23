needsPackage "AssociativeAlgebras";
S = QQ[z];
load "t0data.m2";
for p in {31, 10009} do (
  F := ZZ/p;
  zz := (for a from 2 to p-1 do if (a^2-a+1) % p == 0 then break a);
  toF := e -> (e = sub(e, S); sum(apply(listForm e, (ex, c) -> (numerator c)_F / (denominator c)_F * (zz_F)^(ex_0)))) ;
  A := freeAlgebra(F, {a1,a2,a3,a4});
  mon := j -> A_(j//4) * A_(j%4);
  rels := M -> apply(M, r -> sum(16, j -> (toF(r#j)) * mon j));
  for MM in {("A_p", RP), ("B", IN)} do (
    Q := A / ideal rels MM_1;
    print(MM_0 | " p=" | toString p | " dims " | toString apply(7, d -> numcols ncBasis(d, Q)));
  );
);
