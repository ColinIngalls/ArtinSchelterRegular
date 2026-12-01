Qx<t> := PolynomialRing(Rationals()); fz := Factorization(Evaluate(Polynomial([0,1]), t)*0 + (t-1))[1][1];
if Degree(fz) gt 1 then K1<z> := NumberField(fz); else K1 := Rationals(); z := K1!Roots(fz)[1][1]; end if;
K := K1;
idx := func< i, j | 4*(i-1) + j >;
pair := [2, 3];
load "nf_lib.m";
F := RationalFunctionField(K, 6); AssignNames(~F, ["p1", "p2", "p3", "p4", "p5", "s1"]);
p1 := F.1; p2 := F.2; p3 := F.3; p4 := F.4; p5 := F.5; s1 := F.6; 
z := F!z;
YS := PolynomialRing(F, 16);
y11 := YS.1; y12 := YS.2; y13 := YS.3; y14 := YS.4; y21 := YS.5; y22 := YS.6; y23 := YS.7; y24 := YS.8; y31 := YS.9; y32 := YS.10; y33 := YS.11; y34 := YS.12; y41 := YS.13; y42 := YS.14; y43 := YS.15; y44 := YS.16;
RR := [ YS | y12 + (-1/s1^2*p1*p5 + 1/s1^3*p2*p4)/(p1*p5 + -1*p2*p3)*y21 + (-1/s1^2*p1*p3 + 1/s1^3*p1*p4)/(p1*p5 + -1*p2*p3)*y31 + (-s1^2*p1^2*p3 + s1*p1^2*p4)/(p1*p3*p5 + 1/s1*p1*p4*p5 + -1*p2*p3^2 + -1/s1*p2*p3*p4)*y44,
  y13 + (2/s1^2*p1*p2*p5 + -1/s1^2*p2^2*p3 + -1/s1^3*p2^2*p4)/(p1^2*p5 + -1*p1*p2*p3)*y21 + (1/s1^2*p1*p5 + -1/s1^3*p2*p4)/(p1*p5 + -1*p2*p3)*y31 + (2*s1^2*p1^2*p5 + -s1^2*p1*p2*p3 + -s1*p1*p2*p4)/(p1*p3*p5 + 1/s1*p1*p4*p5 + -1*p2*p3^2 + -1/s1*p2*p3*p4)*y44,
  y14 + 1/s1*y41,
  y22 + (1/2*p1^2*p3*p5 + -1/2/s1*p1^2*p4*p5)/(p1^2*p5^2 + -1*p1*p2*p3*p5 + -1/s1*p1*p2*p4*p5 + 1/2*p2^2*p3^2 + 1/2/s1*p2^2*p3*p4)*y23 + (1/2*p1^2*p3*p5 + -1/2/s1*p1^2*p4*p5)/(p1^2*p5^2 + -1*p1*p2*p3*p5 + -1/s1*p1*p2*p4*p5 + 1/2*p2^2*p3^2 + 1/2/s1*p2^2*p3*p4)*y32 + (1/2*p1^2*p3^2 + -1/2/s1*p1^2*p3*p4)/(p1^2*p5^2 + -1*p1*p2*p3*p5 + -1/s1*p1*p2*p4*p5 + 1/2*p2^2*p3^2 + 1/2/s1*p2^2*p3*p4)*y33,
  y24 + (-s1*p1*p5 + p2*p4)/(p1*p5 + -1*p2*p3)*y42 + (-s1*p1*p3 + p1*p4)/(p1*p5 + -1*p2*p3)*y43,
  y34 + (2*s1*p1*p2*p5 + -s1*p2^2*p3 + -1*p2^2*p4)/(p1^2*p5 + -1*p1*p2*p3)*y42 + (s1*p1*p5 + -1*p2*p4)/(p1*p5 + -1*p2*p3)*y43 ];
M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in RR ]));
assert Rank(M0) eq 6;
Sn := [ <1, 16>, <4, 11> ];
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
  s1 := X[1];
  NR := [ YS | y12 + 1/s1^2*y21 + y44,
    y13 - 1/s1^2*y31,
    y14 + 1/s1*y41,
    y22 + y33,
    y24 + s1*y42,
    y34 - s1*y43 ];
  return Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in NR ]);
end function;
function EtaOK(X)
  C_s1 := X[1];
  return [ F!s1 eq F!(C_s1) ];
end function;
done := false;
for evF in Evs(M0) do
  good := true;
  try
    okF, S, INV := Canon(M0, evF);
    Iv := func< r, c | INV[Index(S, <r, c>)] >;
    X := [ F | s1 ];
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
      printf "NFCERT F61 %o invariants %o jacobian %o/%o eta %o\n", (rk eq #X and forall{ e : e in et | e }) select "OK" else "BAD", #S, rk, #X, et;
      printf "coordinates X(p) = %o\n", X;
      done := true; break evF;
    end if;
  end for;
end for;
if not done then printf "NFCERT F61 BAD no match\n"; end if;
quit;
