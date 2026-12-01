Qx<t> := PolynomialRing(Rationals()); fz := Factorization(Evaluate(Polynomial([0,1]), t)*0 + (t^2-t+1))[1][1];
if Degree(fz) gt 1 then K1<z> := NumberField(fz); else K1 := Rationals(); z := K1!Roots(fz)[1][1]; end if;
K := K1;
idx := func< i, j | 4*(i-1) + j >;
pair := [3, 4];
load "nf_lib.m";
F := RationalFunctionField(K, 8); AssignNames(~F, ["p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8"]);
p1 := F.1; p2 := F.2; p3 := F.3; p4 := F.4; p5 := F.5; p6 := F.6; p7 := F.7; p8 := F.8; 
z := F!z;
YS := PolynomialRing(F, 16);
y11 := YS.1; y12 := YS.2; y13 := YS.3; y14 := YS.4; y21 := YS.5; y22 := YS.6; y23 := YS.7; y24 := YS.8; y31 := YS.9; y32 := YS.10; y33 := YS.11; y34 := YS.12; y41 := YS.13; y42 := YS.14; y43 := YS.15; y44 := YS.16;
RR := [ YS | y11 + (-1/2*p1*p4*p7^2 - 1/2*p2^2*p4*p6 + p2*p5*p7^2)/(p2*p5*p7*p8)*y24 + (1/2*(z - 1)*p1^2*p4*p5*p7^2 + 1/2*(z - 1)*p1*p2^2*p4*p5*p6 + (-z + 1)*p1*p2*p5^2*p7^2 + (-z + 1)*p1*p3*p4^2*p7^2 + (-z + 1)*p2^2*p3*p4^2*p6 + (2*z - 2)*p2*p3*p4*p5*p7^2)/(p1*p2*p4*p5*p7*p8 - p2^2*p5^2*p7*p8 - p2*p3*p4^2*p7*p8)*y32 + (1/2*(z - 1)*p1*p2*p4*p5^2*p7^2 + 1/2*(-z + 1)*p1*p3*p4^3*p7^2 + 1/2*(z - 1)*p2^3*p4*p5^2*p6 + 1/2*(-z + 1)*p2^2*p3*p4^3*p6 + (-z + 1)*p2^2*p5^3*p7^2 + (z - 1)*p2*p3*p4^2*p5*p7^2)/(p1*p2*p4*p5^2*p7*p8 - p2^2*p5^3*p7*p8 - p2*p3*p4^2*p5*p7*p8)*y42,
  y12 + p3*p7/(p2*p6)*y33 + (1/2*p1*p7^2 + 1/2*p2^2*p6)/(p2*p6*p7)*y34 + (1/2*p1*p7^2 - 1/2*p2^2*p6)/(p2*p6*p7)*y43 + p7/p6*y44,
  y13 + (2*z*p1*p2*p4*p7^3 + 2*z*p2^3*p4*p6*p7 - 4*z*p2^2*p5*p7^3)/(p1^2*p7^4 - p2^4*p6^2 - 4*p2*p3*p7^4)*y22 + (z*p1^2*p2*p5^2*p7^4 - z*p1^2*p3*p4^2*p7^4 - 2*z*p1*p2^3*p5^2*p6*p7^2 - 2*z*p1*p2^2*p3*p4^2*p6*p7^2 + z*p2^5*p5^2*p6^2 - z*p2^4*p3*p4^2*p6^2 + 8*z*p2^3*p3*p4*p5*p6*p7^2 - 4*z*p2^2*p3*p5^2*p7^4 + 4*z*p2*p3^2*p4^2*p7^4)/(p1^3*p4*p5*p7^4 - p1^2*p2*p5^2*p7^4 - p1^2*p3*p4^2*p7^4 - p1*p2^4*p4*p5*p6^2 - 4*p1*p2*p3*p4*p5*p7^4 + p2^5*p5^2*p6^2 + p2^4*p3*p4^2*p6^2 + 4*p2^2*p3*p5^2*p7^4 + 4*p2*p3^2*p4^2*p7^4)*y31 + (-z*p1^3*p4^2*p7^4 - 2*z*p1^2*p2^2*p4^2*p6*p7^2 + 2*z*p1^2*p2*p4*p5*p7^4 - z*p1*p2^4*p4^2*p6^2 + 4*z*p1*p2^3*p4*p5*p6*p7^2 + 4*z*p1*p2*p3*p4^2*p7^4 + 2*z*p2^5*p4*p5*p6^2 - 4*z*p2^4*p5^2*p6*p7^2 + 4*z*p2^3*p3*p4^2*p6*p7^2 - 8*z*p2^2*p3*p4*p5*p7^4)/(p1^3*p4*p5*p7^4 - p1^2*p2*p5^2*p7^4 - p1^2*p3*p4^2*p7^4 - p1*p2^4*p4*p5*p6^2 - 4*p1*p2*p3*p4*p5*p7^4 + p2^5*p5^2*p6^2 + p2^4*p3*p4^2*p6^2 + 4*p2^2*p3*p5^2*p7^4 + 4*p2*p3^2*p4^2*p7^4)*y41,
  y14 + (2*z*p1*p2*p5*p7^3 - 2*z*p2^3*p5*p6*p7 - 4*z*p2*p3*p4*p7^3)/(p1^2*p7^4 - p2^4*p6^2 - 4*p2*p3*p7^4)*y22 + (-z*p1^3*p5^2*p7^4 + 2*z*p1^2*p2^2*p5^2*p6*p7^2 + 2*z*p1^2*p3*p4*p5*p7^4 - z*p1*p2^4*p5^2*p6^2 - 4*z*p1*p2^2*p3*p4*p5*p6*p7^2 + 4*z*p1*p2*p3*p5^2*p7^4 + 2*z*p2^4*p3*p4*p5*p6^2 - 4*z*p2^3*p3*p5^2*p6*p7^2 + 4*z*p2^2*p3^2*p4^2*p6*p7^2 - 8*z*p2*p3^2*p4*p5*p7^4)/(p1^3*p4*p5*p7^4 - p1^2*p2*p5^2*p7^4 - p1^2*p3*p4^2*p7^4 - p1*p2^4*p4*p5*p6^2 - 4*p1*p2*p3*p4*p5*p7^4 + p2^5*p5^2*p6^2 + p2^4*p3*p4^2*p6^2 + 4*p2^2*p3*p5^2*p7^4 + 4*p2*p3^2*p4^2*p7^4)*y31 + (-z*p1^2*p2*p5^2*p7^4 + z*p1^2*p3*p4^2*p7^4 + 2*z*p1*p2^3*p5^2*p6*p7^2 + 2*z*p1*p2^2*p3*p4^2*p6*p7^2 - z*p2^5*p5^2*p6^2 + z*p2^4*p3*p4^2*p6^2 - 8*z*p2^3*p3*p4*p5*p6*p7^2 + 4*z*p2^2*p3*p5^2*p7^4 - 4*z*p2*p3^2*p4^2*p7^4)/(p1^3*p4*p5*p7^4 - p1^2*p2*p5^2*p7^4 - p1^2*p3*p4^2*p7^4 - p1*p2^4*p4*p5*p6^2 - 4*p1*p2*p3*p4*p5*p7^4 + p2^5*p5^2*p6^2 + p2^4*p3*p4^2*p6^2 + 4*p2^2*p3*p5^2*p7^4 + 4*p2*p3^2*p4^2*p7^4)*y41,
  y21 + -z*p3*p7/(p2*p6)*y33 + (-1/2*z*p1*p7^2 + 1/2*z*p2^2*p6)/(p2*p6*p7)*y34 + (-1/2*z*p1*p7^2 - 1/2*z*p2^2*p6)/(p2*p6*p7)*y43 + -z*p7/p6*y44,
  y23 + p4/p5*y24 + (-z + 1)*y32 + (-z + 1)*p4/p5*y42 ];
M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in RR ]));
assert Rank(M0) eq 6;
Sn := [ <1, 14>, <2, 15>, <5, 16> ];
function Canon(M, ev)
  ok, Nm := NmatOf(EchelonForm(M), 1, pair);
  if not ok then return false, _, _; end if;
  Mg := EigenTransform(EchelonForm(M), pair, Nm, ev);
  S := Support(Mg);
  return true, S, TorusInvariants(Mg, S, Sn);
end function;
function Evs(M)
  ok, Nm := NmatOf(EchelonForm(M), 1, pair);
  if not ok then return []; end if;
  r := [ x[1] : x in Roots(CharacteristicPolynomial(Nm)) ];
  return #r eq 2 select [ r, Reverse(r) ] else [];
end function;
function NFmat(X)
  alpha := X[1];
  beta := X[2];
  NR := [ YS | (alpha + 1)*y11 + (z*alpha - z)*y24 + 2*z*alpha*y32 + (alpha + 1)*y42,
    y12 + z*alpha*y33 - y34 + y43 + z^2*y44,
    y13 + z*y31,
    y14 + beta*y22 - z*y41,
    y21 - z^2*alpha*y33 - z*y34 + z*y43 + y44,
    y23 - z^2*y24 - z^2*y32 - z*y42 ];
  return Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in NR ]);
end function;
function EtaOK(X)
  C_alpha := X[1];
  C_beta := X[2];
  return [ true ];
end function;
done := false;
for evF in Evs(M0) do
  good := true;
  try
    okF, S, INV := Canon(M0, evF);
    Iv := func< r, c | INV[Index(S, <r, c>)] >;
    X := [ F | Iv(2, 11)/z, Iv(4, 6) ];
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
      printf "NFCERT F86 %o invariants %o jacobian %o/%o eta %o\n", (rk eq #X and forall{ e : e in et | e }) select "OK" else "BAD", #S, rk, #X, "none";
      printf "coordinates X(p) = %o\n", X;
      done := true; break evF;
    end if;
  end for;
end for;
if not done then printf "NFCERT F86 BAD no match\n"; end if;
quit;
