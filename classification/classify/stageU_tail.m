// ---- stage U tail: is family A (generic point) in the CLOSURE of a family Z of a stratum
// with fewer atoms (an ordinary, non-twist degeneration)?  Same containment test as stage T,
// with no twist, against the closure of Z in (s-torus) x (coefficients): Z's generators
// with denominators cleared, saturated by the denominators and the s-variables.  A hit:
// Y_A lies in the boundary of the bigger family Z (Y_A is then not a component).
tT := Realtime();
Dd := D;
cont := func< w | [ #[p : p in [1..Dd] | w[p] eq i] : i in [1..Dd] ] >;
rotw := func< w | [w[D]] cat w[1..D-1] >;
live := [ k : k in [1..NC] | pt[k] ne 0 ];
// no twist: the generic point of A itself
Ft2 := Ft;
if not assigned K1 then K1 := K; end if;
toFt2 := func< x | Ft!(K1!x) >;
omt := omega; etat := etaF;
// UBASIS (optional, a D x D matrix C over K): rewrite omega in the basis y with x_d = sum_k C[k,d] y_k (an element of the
// centraliser of the Nakayama automorphism, e.g. the eigenbasis of a first-order splitting of a repeated eigenvalue)
if assigned UDIAG and UDIAG and assigned w0 then
    ov := [ KK!0 : k in [1..D^4] ]; ovr := ov;
    for w in Keys(omt) do ov[w4i(w[1], w[2], w[3], w[4])] := Spec(omt[w]); ovr[w4i(w[4], w[3], w[2], w[1])] := Spec(omt[w]); end for;
    printf "UDIAG omega vs w0: proportional %o, reversed proportional %o, supports equal %o\n",
        Rank(Matrix(KK, [ov, w0])) eq 1, Rank(Matrix(KK, [ovr, w0])) eq 1, { k : k in [1..D^4] | ov[k] ne 0 } eq { k : k in [1..D^4] | w0[k] ne 0 };
end if;
if assigned UBASIS then
    // UBASIS is computed at the specialisation Spec of the generic point (stageOb2 NAK block): run the containment
    // test at that same point (for a rigid A every point is the same algebra up to the torus, so a hit is a certificate)
    if assigned UFIELD then UF := UFIELD; else UF := KK; end if;
    Ft2 := UF; toFt2 := func< x | UF!(KK!(K1!x)) >;
    om1 := AssociativeArray(); for w in Keys(omt) do om1[w] := UF!Spec(omt[w]); end for; omt := om1;
    // eta in the y-basis: y_k = sum_d Binv[d,k] x_d (Binv = UBASIS^-1) lies in one eta-eigenspace of the x_d
    Binv := UBASIS^-1;
    etat := [ UF!Spec(etaF[ Min([ d : d in [1..D] | Binv[d, k] ne 0 ]) ]) : k in [1..D] ];
    assert forall{ <d, k> : d, k in [1..D] | Binv[d, k] eq 0 or UF!Spec(etaF[d]) eq etat[k] };
    om2 := AssociativeArray();
    for w in Keys(omt) do
        if omt[w] eq 0 then continue; end if;
        for u1, u2, u3, u4 in [1..D] do
            cf := UBASIS[u1, w[1]] * UBASIS[u2, w[2]] * UBASIS[u3, w[3]] * UBASIS[u4, w[4]];
            if cf ne 0 then
                uu := [u1, u2, u3, u4];
                if IsDefined(om2, uu) then om2[uu] +:= Ft2!cf * omt[w]; else om2[uu] := Ft2!cf * omt[w]; end if;
            end if;
        end for;
    end for;
    omt := AssociativeArray(); for w in Keys(om2) do if om2[w] ne 0 then omt[w] := om2[w]; end if; end for;
    printf "UBASIS applied: %o words\n", #Keys(omt);
end if;
// closure of each target component in (s-torus) x (coefficient space): clear denominators,
// saturate by the denominators and by the s-variables
PRc := PolynomialRing(K, #PB + NCB);
function ClosureGens(GensB)
    mm := #PB;
    gs := []; dens := PRc!1;
    for g in GensB do
        cs, ms := CoefficientsAndMonomials(g);
        if mm eq 0 then
            nums := [ PRc!cs[i] : i in [1..#cs] ]; d := PRc!1;
        else
            dd := LCM([ Denominator(x) : x in cs ]);
            nums := [ Evaluate(Numerator(cs[i] * dd), [ PRc.j : j in [1..mm] ]) : i in [1..#cs] ];
            d := Evaluate(dd, [ PRc.j : j in [1..mm] ]);
        end if;
        Append(~gs, &+[ PRc | nums[i] * &*[ PRc | PRc.(mm + j)^Degree(ms[i], cB[j]) : j in [1..NCB] ] : i in [1..#cs] ]);
        dens *:= d;
    end for;
    J := ideal< PRc | gs >;
    J := Saturation(J, dens * &*[ PRc | PRc.j : j in [1..mm] ]);
    return Basis(J);
end function;
ClosB := [* ClosureGens(OthersB[bi][3]) : bi in [1..#OthersB] *];
AllRotB := {};
for k in [1..NCB] do w := WordsB[k]; for st in [1..D] do Include(~AllRotB, w); w := rotw(w); end for; end for;
mB := #PB;
if mB gt 0 then
    QinvB := Transpose(Solution(Transpose(Matrix(Integers(), mB, D, PB)), IdentityMatrix(Integers(), mB)));
else
    QinvB := IdentityMatrix(Integers(), D);
end if;
sigmas := [ k : k in [1..Max(N,1)] | Gcd(k, Max(N,1)) eq 1 ];
if Degree(K) eq 1 then sigHom := func< k, x | x >;
else sigHom := func< k, x | (hom< K -> K | z^k >)(x) >; end if;

function EvalFB(x, k, sp)
    if mB eq 0 then return toFt2(sigHom(k, x)); end if;
    ev := func< f | &+[ Ft2 | toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], j) : j in [1..mB] ] : i in [1..#cs] ]
                    where cs, ms := CoefficientsAndMonomials(f) >;
    return ev(Numerator(x)) / ev(Denominator(x));
end function;

function ContainedB(etap, omp, k, GensB)
    zk := toFt2(sigHom(k, zB));
    sp := [];
    if mB gt 0 then
        y := [ etap[i] / zk^EB[i] : i in [1..D] ];
        sp := [ &*[ Ft2 | y[i]^QinvB[i, j] : i in [1..D] ] : j in [1..mB] ];
    end if;
    if exists{ i : i in [1..D] | zk^EB[i] * &*[ Ft2 | sp[j]^PB[j][i] : j in [1..mB] ] ne etap[i] } then
        return "eta_off_stratum";
    end if;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then return "support_off_stratum"; end if;
    cp := [ IsDefined(omp, WordsB[j]) select omp[WordsB[j]] else Ft2!0 : j in [1..NCB] ];
    for g in GensB do      // closure generators in K[s, c]
        cs, ms := CoefficientsAndMonomials(g);
        val := &+[ Ft2 | toFt2(sigHom(k, cs[i])) * &*[ Ft2 | sp[j]^Degree(ms[i], PRc.j) : j in [1..mB] ]
                         * &*[ Ft2 | cp[j]^Degree(ms[i], PRc.(mB + j)) : j in [1..NCB] ] : i in [1..#cs] ];
        if val ne 0 then return "not_contained"; end if;
    end for;
    return "CONTAINED";
end function;

if assigned UDIAG and UDIAG then
    best := 10^6; bestpi := Id(Sym(D)); bestoff := [];
    for pi in Sym(D) do
        off := [ [ w[p]^pi : p in [1..D] ] : w in Keys(omt) | omt[w] ne 0 and [ w[p]^pi : p in [1..D] ] notin AllRotB ];
        if #off lt best then best := #off; bestpi := pi; bestoff := off; end if;
    end for;
    printf "UDIAG %o omega words %o, allowed words in B %o; best permutation %o leaves %o words outside: %o\n", label,
        #[ w : w in Keys(omt) | omt[w] ne 0 ], #AllRotB, [ i^bestpi : i in [1..D] ], best, bestoff;
end if;
hits := []; reasons := {};
for pi in Sym(D) do
    etap := [ Ft2!0 : i in [1..D] ];
    for i in [1..D] do etap[i^pi] := etat[i]; end for;
    omp := AssociativeArray();
    for w in Keys(omt) do omp[[ w[p]^pi : p in [1..D] ]] := omt[w]; end for;
    if exists{ w : w in Keys(omp) | omp[w] ne 0 and w notin AllRotB } then Include(~reasons, "support"); continue; end if;
    for k in sigmas do
        for bi in [1..#OthersB] do
            st := ContainedB(etap, omp, k, ClosB[bi]);
            Include(~reasons, st);
            if st eq "CONTAINED" then
                Append(~hits, OthersB[bi][1] cat ":" cat OthersB[bi][2]);
                printf "UCONTAINED %o %o %o pi=%o k=%o\n", label, OthersB[bi][1], OthersB[bi][2], [ i^pi : i in [1..D] ], k;
            end if;
        end for;
    end for;
end for;
printf "URESULT %o target_stratum %o hits %o reasons %o (%.1os)\n", label, StratumB, Setseq(Set(hits)), reasons, Realtime(tT);
printf "UDONE %o\n", label;
quit;
