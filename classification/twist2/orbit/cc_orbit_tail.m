// cc_orbit_tail.m (2026-11-21): open-orbit check at the point used by a minimal-twist witness computation.
// Appended after the REL lines of a stage-C script.  The point: VALS if assigned in the header (the AUTSPEC values of
// cc_aut_tail.m), else the SetSeed(1) specialisation of cc_lie/param/finaut_tail.m (code copied verbatim), then
// s = 1 for rank < 4 strata.  Check: rank of the infinitesimal action of C_eta x G_m on omega (as in the MODULI block
// of stageC_template.m) at the point = rank at the generic point = fibre_dim + 1  =>  the orbit of the point has the
// dimension of the component (projectively), so it is the dense orbit (the component is irreducible and C_eta-stable).
Fspec := CoefficientRing(Ft);
nv := Rank(Ft);
if assigned VALS then
    vals := [ Fspec!x : x in VALS ]; tries := 0;
    Es := Matrix(Fspec, NRel, D^2, [ Evaluate(Eg[i,j], vals) : j in [1..D^2], i in [1..NRel] ]);
    assert Rank(Es) eq NRel;
else
SetSeed(1);
ok := false; tries := 0;
while not ok and tries lt 20 do
    tries +:= 1;
    vals := [ Fspec!Random([2..60]) : i in [1..nv] ];
    try
        Es := Matrix(Fspec, NRel, D^2, [ Evaluate(Eg[i,j], vals) : j in [1..D^2], i in [1..NRel] ]);
        ok := Rank(Es) eq NRel;
    catch e
        ok := false;
    end try;
end while;
assert ok;
end if;
S1 := Type(Fspec) eq FldFunRat;
K0 := S1 select BaseRing(Fspec) else Fspec;
spec := function(x)
    y := nv gt 0 select Evaluate(Ft!x, vals) else Fspec!x;
    if S1 then y := Evaluate(y, [ K0!1 : k in [1..Rank(Fspec)] ]); end if;
    return y;
end function;
printf "ORBITPOINT %o vals=%o tries=%o s=1:%o\n", label, vals, tries, S1;
omega := AssociativeArray();
for k in [1..NC] do
    w := Words[k]; coef := Ft!1;
    for step in [1..D] do
        if IsDefined(omega, w) then break; end if;
        omega[w] := pt[k] * coef;
        coef *:= etaF[w[D]];
        w := [w[D]] cat w[1..D-1];
    end for;
end for;
cent := [ <a, b> : a, b in [1..D] | etaF[a] eq etaF[b] ];
vecs := [];
for ab in cent do
    a, b := Explode(ab);
    act := AssociativeArray();
    for w in Keys(omega) do
        for p in [1..D] do
            if w[p] eq b then
                w2 := w; w2[p] := a;
                act[w2] := (IsDefined(act, w2) select act[w2] else Ft!0) + omega[w];
            end if;
        end for;
    end for;
    Append(~vecs, [ IsDefined(act, Words[k]) select act[Words[k]] else Ft!0 : k in [1..NC] ]);
end for;
Append(~vecs, pt);
Mg := Matrix(Ft, #vecs, NC, &cat vecs);
rg := Rank(Mg);
Mp := Matrix(#vecs, NC, [ spec(x) : x in &cat vecs ]);
rp := Rank(Mp);
fibdim := dimQ - 1;
printf "ORBITCHECK %o fibre_dim=%o generic_orbit_dim=%o point_orbit_dim=%o centraliser_dim=%o dense=%o\n",
    label, fibdim, rg - 1, rp - 1, #cent, rp - 1 eq fibdim;
quit;
