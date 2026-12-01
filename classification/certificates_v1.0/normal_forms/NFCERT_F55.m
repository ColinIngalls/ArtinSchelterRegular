Qx<t> := PolynomialRing(Rationals()); fz := Factorization(t^4-t^3+t^2-t+1)[1][1];
if Degree(fz) gt 1 then K<z> := NumberField(fz); else K := Rationals(); z := K!Roots(fz)[1][1]; end if;
idx := func< i, j | 4*(i-1) + j >;
pair := [];
load "nf_lib.m";
F := RationalFunctionField(K, 5); AssignNames(~F, ["p1", "p2", "p3", "p4", "p5"]);
p1 := F.1; p2 := F.2; p3 := F.3; p4 := F.4; p5 := F.5; 
z := F!z;
YS := PolynomialRing(F, 16);
y11 := YS.1; y12 := YS.2; y13 := YS.3; y14 := YS.4; y21 := YS.5; y22 := YS.6; y23 := YS.7; y24 := YS.8; y31 := YS.9; y32 := YS.10; y33 := YS.11; y34 := YS.12; y41 := YS.13; y42 := YS.14; y43 := YS.15; y44 := YS.16;
RR := [ YS | y11 + (-z^3 + z^2 - z + 1)*p1^3*p3/(p1^3*p5 - 2*p2^2*p4^2)*y23 + -p1^3*p3/(p1^3*p5 - 2*p2^2*p4^2)*y32,
  y12 + 1/2*p1^2/(p2*p4)*y34 + -1/2*z*p1^2/(p2*p4)*y43,
  y13 + -z^3*y31 + -z^3*p1/p4*y44,
  y14 + z^2*p1*p3/(p2*p4)*y22 + (z^3 - z^2 + z - 1)*y41,
  y21 + -1/2*z^3*p1^2/(p2*p4)*y34 + 1/2*(z^3 - z^2 + z - 1)*p1^2/(p2*p4)*y43,
  y24 + (z^3 - z^2 + z - 1)*p1/p2*y33 + z^2*y42 ];
M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in RR ]));
assert Rank(M0) eq 6;
Sn := [ <2, 12>, <3, 16>, <4, 6> ];
function Canon(M, ev)
  Mg := EchelonForm(M); S := Support(Mg);
  return true, S, TorusInvariants(Mg, S, Sn);
end function;
function Evs(M) return [ [] ]; end function;
function NFmat(X)
  alpha := X[1];
  NR := [ YS | y11 + alpha*y23 - z*alpha*y32,
    y12 + y34 - z*y43,
    y13 - z^3*y31 + y44,
    y14 + y22 + z^4*y41,
    y21 - z^3*y34 + z^4*y43,
    y24 + 2*z^2*y33 + z^2*y42 ];
  return Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in NR ]);
end function;
function EtaOK(X)
  C_alpha := X[1];
  return [ true ];
end function;
done := false;
for evF in Evs(M0) do
  good := true;
  try
    okF, S, INV := Canon(M0, evF);
    Iv := func< r, c | INV[Index(S, <r, c>)] >;
    X := [ F | Iv(1, 7) ];
    NM := NFmat(X);
  catch e
    good := false;
  end try;
  if not good or Rank(NM) ne 6 then continue; end if;
  for ev2 in Evs(NM) do
    try
      ok3, S2, INV2 := Canon(NM, ev2);
    catch e
      ok3 := false;
    end try;
    if ok3 and Seqset(S2) eq Seqset(S) and forall{ k : k in [1..#S] | INV2[Index(S2, S[k])] eq INV[k] } then
      nv := Rank(F);
      Dq := func< f, i | (Derivative(Numerator(f), i)*Denominator(f) - Numerator(f)*Derivative(Denominator(f), i)) / Denominator(f)^2 >;
      rk := 0;
      if #X gt 0 then
        J := [ [ Dq(x, i) : i in [1..nv] ] : x in X ];
        for tries in [1..10] do
          pt := [ K!Random([-30..30])/Random([1..30]) : i in [1..nv] ];
          try
            Jp := Matrix(K, #X, nv, [ Evaluate(Numerator(J[r][i]), pt)/Evaluate(Denominator(J[r][i]), pt) : i in [1..nv], r in [1..#X] ]);
            rk := Max(rk, Rank(Jp)); if rk eq #X then break; end if;
          catch e ; end try;
        end for;
      end if;
      et := EtaOK(X);
      printf "NFCERT F55 %o invariants %o jacobian %o/%o eta %o\n", (rk eq #X and forall{ e : e in et | e }) select "OK" else "BAD", #S, rk, #X, "none";
      printf "coordinates X(p) = %o\n", X;
      done := true; break evF;
    end if;
  end for;
end for;
if not done then printf "NFCERT F55 BAD no match\n"; end if;
quit;
