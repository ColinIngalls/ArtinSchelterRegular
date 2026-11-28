Qx<t> := PolynomialRing(Rationals()); fz := Factorization(t^4-t^3+t^2-t+1)[1][1];
if Degree(fz) gt 1 then K<z> := NumberField(fz); else K := Rationals(); z := K!Roots(fz)[1][1]; end if;
zK := z; ordz := 20;
Ft := RationalFunctionField(K, 1); AssignNames(~Ft, ["alpha"]);
C_alpha := Ft.1; 

function PrK(c)   // c in K: "q*z^k" when c = q z^k, else the power-basis polynomial in parentheses
  if c eq 0 then return "0"; end if;
  if Type(K) ne FldRat then
    for k in [0..2*ordz-1] do
      ok, q := IsCoercible(Rationals(), c / zK^k);
      if ok then
        zs := k eq 0 select "" else (k eq 1 select "z" else Sprintf("z^%o", k));
        if zs eq "" then return Sprint(q); end if;
        if q eq 1 then return zs; elif q eq -1 then return "-" cat zs; else return Sprint(q) cat "*" cat zs; end if;
      end if;
    end for;
  end if;
  s := Sprint(c);
  return ("+" in s or "-" in s[2..#s]) select "(" cat s cat ")" else s;
end function;
function PrP(f)   // multivariate polynomial over K (or element of K)
  if Type(f) ne RngMPolElt then return PrK(K!f); end if;
  cs, ms := CoefficientsAndMonomials(f);
  out := "";
  for i in [1..#cs] do
    c := PrK(cs[i]); m := Sprint(ms[i]);
    if m eq "1" then t := c; elif c eq "1" then t := m; elif c eq "-1" then t := "-" cat m; else t := c cat "*" cat m; end if;
    if i gt 1 then
      if t[1] eq "-" then out cat:= " - " cat t[2..#t]; else out cat:= " + " cat t; end if;
    else out := t; end if;
  end for;
  return out;
end function;
function PrF(f)
  if Type(Parent(f)) ne FldFunRat then return PrK(K!f); end if;
  n := PrP(Numerator(f)); d := Denominator(f);
  if d eq 1 then return n; end if;
  ds := PrP(d);
  if #Terms(d) gt 1 or "*" in ds or "+" in ds or "-" in ds[2..#ds] then ds := "(" cat ds cat ")"; end if;
  if #Terms(Numerator(f)) gt 1 then n := "(" cat n cat ")"; end if;
  return n cat "/" cat ds;
end function;
z := Ft!z;
printf "ENT 1 1 %o\n", PrF(Ft!(1));
printf "ENT 1 7 %o\n", PrF(Ft!(C_alpha));
printf "ENT 1 10 %o\n", PrF(Ft!((C_alpha)/(z^3 - z^2 + z - 1)));
printf "ENT 2 2 %o\n", PrF(Ft!(1));
printf "ENT 2 12 %o\n", PrF(Ft!(1));
printf "ENT 2 15 %o\n", PrF(Ft!(-z));
printf "ENT 3 3 %o\n", PrF(Ft!(1));
printf "ENT 3 9 %o\n", PrF(Ft!(-z^3));
printf "ENT 3 16 %o\n", PrF(Ft!(1));
printf "ENT 4 4 %o\n", PrF(Ft!(1));
printf "ENT 4 6 %o\n", PrF(Ft!(1));
printf "ENT 4 13 %o\n", PrF(Ft!(z^3 - z^2 + z - 1));
printf "ENT 5 5 %o\n", PrF(Ft!(1));
printf "ENT 5 12 %o\n", PrF(Ft!(-z^3));
printf "ENT 5 15 %o\n", PrF(Ft!(z^3 - z^2 + z - 1));
printf "ENT 6 8 %o\n", PrF(Ft!(1));
printf "ENT 6 11 %o\n", PrF(Ft!(2*z^2));
printf "ENT 6 14 %o\n", PrF(Ft!(z^2));
quit;
