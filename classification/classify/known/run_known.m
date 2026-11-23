// Known algebras (Bhatoy-Ingalls repo) vs the dim-4 classifier strata.
// For each algebra: exact Nakayama eigenvalues at 2 random parameter points,
// the stratum they lie in (atom set T up to S4 + coset of the stratum's torus),
// and the X400 invariant at the first point (same InvX400 as stage D).
// Output lines:
//   KNAK  <name> diag=<bool> trial=<t> nsat=<#atoms> strata=[ <id, #perms> ... ]
//   KX400 <name> <X400>
SetQuitOnError(false);
SetColumns(0);
load "Algebras.m";
load "NakayamaQuiet.m";
load "superpotential.m";
load "invariants_lib.m";
load "strata_data.m";
load "alglist.m";          // AllAlgs := [* <name, alg> ... *]

Perms := [ [ i^g : i in [1..4] ] : g in Sym(4) ];

function IsBaseField(K)
    return Type(K) in {FldRat, FldNum, FldCyc, FldQuad};
end function;

// specialise an element of the algebra's field at pt (exactly, into its constant field)
function SpecB(f, pt)
    K := Parent(f);
    if IsBaseField(K) then return f; end if;
    num := Numerator(f); den := Denominator(f);
    R := Parent(num);
    if Type(R) eq RngUPol then
        a := Evaluate(num, pt[1]); b := Evaluate(den, pt[1]);
    else
        a := Evaluate(num, pt[1..Rank(R)]); b := Evaluate(den, pt[1..Rank(R)]);
    end if;
    error if b eq 0, "zero denominator";
    return a/b;
end function;

// satisfied atoms of eta (a sequence of 4 field elements)
SatSet := func< ev | { a : a in Atoms | &*[ ev[i]^a[i] : i in [1..4] ] eq 1 } >;

// eta in the coset zeta_N^e * (identity component of {eta : eta^a = 1, a in T})?
// Identity component = image of the torus s -> s^P; its characters vanish on
// the saturated lattice Lsat = { a : P a = 0 }.  Test eta^a = zeta^(e.a) on a basis
// of Lsat, for every primitive N-th root zeta (Galois-conjugate strata both match).
function InCoset(ev, N, e, P)
    if #P eq 0 then
        B := [ [ i eq j select 1 else 0 : j in [1..4] ] : i in [1..4] ];
    else
        K := KernelMatrix(Transpose(Matrix(Integers(), #P, 4, &cat P)));
        B := [ Eltseq(K[i]) : i in [1..Nrows(K)] ];
    end if;
    L := Parent(ev[1]);
    if N le 2 then
        zs := [ L!(-1)^(N - 1) ];
    else
        Phi := PolynomialRing(L)!CyclotomicPolynomial(N);
        rts := Roots(Phi);
        if #rts eq 0 then
            L := ext< L | Factorization(Phi)[1][1] >;
            ev := [ L!x : x in ev ];
            zs := [ L.1^u : u in [1..N] | Gcd(u, N) eq 1 ];
        else
            zs := [ r[1] : r in rts ];
        end if;
    end if;
    return exists{ z : z in zs |
        forall{ a : a in B | &*[ ev[i]^a[i] : i in [1..4] ] eq z^(&+[ a[i]*e[i] : i in [1..4] ]) } };
end function;

function FindStrata(ev)
    S := SatSet(ev);
    out := [];
    for st in Strata do
        id, T, N, e, P := Explode(st);
        if #T ne #S then continue; end if;
        for p in Perms do
            // satisfied set of (ev[p[1]], .., ev[p[4]]) = { (b[p[1]], .., b[p[4]]) : b in S }
            if { [ b[p[i]] : i in [1..4] ] : b in S } eq T then
                if InCoset([ ev[p[i]] : i in [1..4] ], N, e, P) then
                    Append(~out, <id, p>);
                end if;
            end if;
        end for;
    end for;
    return out, S;
end function;

procedure Report(name, alg)
    t0 := Realtime();
    alg := <CoefficientRing(alg[2]), alg[2], alg[3], alg[4]>;  // repo tuples sometimes carry the wrong field in slot 1
    try
        M := nakayamaAut(alg);
    catch e
        printf "KERR %o nakayama %o\n", name, e`Object; return;
    end try;
    K := alg[1];
    mp := MinimalPolynomial(M);
    diag := Discriminant(mp) ne 0 or Degree(mp) eq 1;
    cp := CharacteristicPolynomial(M);
    ngens := IsBaseField(K) select 0 else Rank(Parent(Numerator(K!1)));
    x400done := false;
    for trial in [1..2] do
        pt := [ Random([-97..97]) / Random([2..53]) : i in [1..Max(ngens, 1)] ];
        pt := [ x eq 0 select 3/7 else x : x in pt ];
        try
            cpB := Polynomial([ SpecB(c, pt) : c in Eltseq(cp) ]);
            L := SplittingField(cpB);
            rts := Roots(cpB, L);
            ev := &cat [ [ r[1] : j in [1..r[2]] ] : r in rts ];
        catch e
            printf "KERR %o trial %o spec/split %o\n", name, trial, e`Object; continue;
        end try;
        if #ev ne 4 then printf "KERR %o trial %o root count %o\n", name, trial, #ev; continue; end if;
        ids, S := FindStrata(ev);
        printf "KNAK %o diag=%o trial=%o nsat=%o strata=%o (%.1os)\n", name, diag, trial, #S,
            [ <i, #[ t : t in ids | t[1] eq i ]> : i in Sort(Setseq({ t[1] : t in ids })) ], Realtime(t0);
        if not x400done then
            try
                B := Parent(SpecB(K!1, pt));
                Kb := WithI(B);
                FA<y1,y2,y3,y4> := FreeAlgebra(Kb, 4);
                ys := [y1,y2,y3,y4];
                rels := [];
                for r in alg[3] do
                    cs := Coefficients(r); ms := Monomials(r);
                    Append(~rels, &+[ FA | Kb!SpecB(cs[k], pt) * &*[ ys[j] : j in ElementToSequence(ms[k]) ] : k in [1..#cs] ]);
                end for;
                x := InvX400(<Kb, FA, rels, ys>);
                printf "KX400 %o %o (%.1os)\n", name, x, Realtime(t0);
                x400done := true;
            catch e
                printf "KERR %o X400 %o\n", name, e`Object;
            end try;
        end if;
    end for;
end procedure;

for pr in AllAlgs do
    Report(pr[1], pr[2]);
end for;
printf "KDONE\n";
quit;
