// experiment: s as a polynomial variable, one block per dual pair
SetColumns(0); t0 := Realtime();
K<z> := CyclotomicField(N); m := #P;
R<[v]> := PolynomialRing(K, m + NC);      // v[1..m] = s, v[m+1..] = c
s := [ v[j] : j in [1..m] ]; c := [ v[m+k] : k in [1..NC] ];
// eta_i = z^E s^P with negative exponents: clear by multiplying rows later -- use Laurent via
// substituting s -> monomials; here entries use eta^t[4]; t[4] >= 0 always, P may be negative:
// work with F = Frac(R) for the matrix, then clear denominators per minor.
FF := FieldOfFractions(R);
eta := [ FF!(z^E[i]) * &*[ FF | FF!s[j]^P[j][i] : j in [1..m] ] : i in [1..D] ];
M := ZeroMatrix(FF, NR, D^2);
for t in Entries do M[t[1], t[2]] +:= FF!c[t[3]] * &*[ eta[i]^t[4][i] : i in [1..D] ]; end for;
keep := [ i : i in [1..#Blocks] | not exists{pr : pr in DualPairs | pr[2] eq i} ];
gens := [];
for i in keep do
    B := Submatrix(M, Blocks[i][1], Blocks[i][2]);
    r := OnlyCombo[i];
    gens cat:= [ Numerator(x) : x in Minors(B, r + 1) | x ne 0 ];
end for;
I := ideal< R | gens >;
printf "EXP %o gens %o (%.1os)\n", StratumId, #gens, Realtime(t0);
I := Saturation(I, &*s);
printf "EXP saturated by s (%.1os)\n", Realtime(t0);
if Mode eq 1 then
    P1 := MinimalPrimes(I);  // over K with s a variable
    printf "EXP minimal primes %o dims %o (%.1os)\n", #P1, [ Dimension(p) : p in P1 ], Realtime(t0);
else
    P1 := RadicalDecomposition(I);
    printf "EXP radical decomposition %o dims %o (%.1os)\n", #P1, [ Dimension(p) : p in P1 ], Realtime(t0);
end if;
quit;
