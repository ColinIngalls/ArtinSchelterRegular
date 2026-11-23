// Heavy (set in the header): false -> X400 only (fast); true -> X210, X101, X020.
// ---- stage D tail (appended to a stage-C candidate job with DoHilbert := false):
// specialise the generic relations, adjoin i, compute discrete invariants.
relsData := false;
for off in [0..6] do
    try
        rd := [ [ <SpecElt(Eg[r, j], off), (j-1) div 4 + 1, (j-1) mod 4 + 1> : j in [1..16] | Eg[r, j] ne 0 ] : r in [1..6] ];
        Kb0 := BaseNumberField(Ft);
        Ms := Matrix(Kb0, 6, 16, [ &+[ Kb0 | t[1] : t in rd[r] | 4*(t[2]-1) + t[3] eq j ] : j in [1..16], r in [1..6] ]);
        if Rank(Ms) eq 6 and forall{r : r in rd | forall{t : t in r | t[1] ne 0}} then
            relsData := rd; specOff := off; break;
        end if;
    catch err
        ;
    end try;
end for;
if Type(relsData) eq BoolElt then
    printf "SPEC %o FAILED\n", label; quit;
end if;
Kb := WithI(BaseNumberField(Ft));
X := PolynomialRing(Kb).1;
i := Roots(X^2 + 1)[1][1];
alg := MakeAlgebra(Kb, relsData);
printf "SPEC %o offset=%o field_degree=%o\n", label, specOff, Degree(Kb, Rationals());
for r in alg[3] do printf "SPECREL %o %o\n", label, r; end for;
load "inv_X210.m"; load "inv_X020.m"; load "inv_X101.m";
if not Heavy then
tI := Realtime();
try x := InvX400(alg); printf "INV %o X400 %o (%.1os)\n", label, x, Realtime(tI); catch err printf "INV %o X400 ERROR %o\n", label, err`Object; end try;
else
tI := Realtime();
try a1, a2 := DiscreteInvariantsX210(alg); printf "INV %o X210 %o %o (%.1os)\n", label, a1, a2, Realtime(tI); catch err printf "INV %o X210 ERROR %o\n", label, err`Object; end try;
tI := Realtime();
try a1, a2, a3, a4 := DiscreteInvariantsX101(alg); printf "INV %o X101 %o %o %o %o (%.1os)\n", label, a1, a2, a3, a4, Realtime(tI); catch err printf "INV %o X101 ERROR %o\n", label, err`Object; end try;
tI := Realtime();
try a1, a2, a3, a4 := DiscreteInvariantsX020(alg); printf "INV %o X020 %o %o %o %o (%.1os)\n", label, a1, a2, a3, a4, Realtime(tI); catch err printf "INV %o X020 ERROR %o\n", label, err`Object; end try;
end if;
printf "DDONE %o (%.1os)\n", label, Realtime(t0);
quit;
