// ---- stage DOM_gen tail (2026-11-22, final1122 item 5): DOMAIN certificate at the GENERIC point (over Ft, exact).
// Appended after stageK_tail.m and stageR_tail.m (final quit removed): Mg, Ft, D, NRel, label, InitialSpace, OreTest.
// Search lam in [0..LMAX]^D; In = lowest-lam-weight parts of R (over Ft).  If In passes OreTest (A or A^op), then
// B = T(V)/(In) = B'[x_i; sigma, delta] with B' AS-regular of dim 3 (a noetherian domain [ATV90 Sect 8, ATV91 3.9]),
// so B is a noetherian domain with H_B = (1-t)^-4 and, since H_A = (1-t)^-4 generically, gr A = B: the generic A
// is a noetherian domain (filtration lemma), on the open set where the leading coefficients (DOMLC) are nonzero.
// SKEWPOLY: In = span{ x_i x_j - q_ij x_j x_i } (all six pairs, q_ij != 0).
if not assigned LMAX then LMAX := 3; end if;
tG := Realtime();
Rb := EchelonForm(Mg); Rb := Submatrix(Rb, 1, 1, NRel, D^2);
function IsSkewPoly(In, n)
    if Nrows(In) ne Binomial(n, 2) then return false; end if;
    for r in [1..Nrows(In)] do
        sup := [ j : j in [1..n^2] | In[r, j] ne 0 ];
        if #sup ne 2 then return false; end if;
        a := (sup[1]-1) div n + 1; b := (sup[1]-1) mod n + 1;
        if a eq b or sup[2] ne (b-1)*n + a then return false; end if;
    end for;
    return true;
end function;
domok := false; domwhy := ""; skew := false; ntried := 0;
seen := [];
for v in CartesianPower([0..LMAX], D) do
    lam := [ v[i] : i in [1..D] ];
    In := InitialSpace(Rb, D, lam);
    if Nrows(In) ne NRel then continue; end if;
    if exists{S : S in seen | S eq In} then continue; end if;
    Append(~seen, In); ntried +:= 1;
    if assigned SKEWONLY and not IsSkewPoly(In, D) then continue; end if;
    swap := [ ((j-1) mod D) * D + (j-1) div D + 1 : j in [1..D^2] ];
    Inop := Matrix(Ft, Nrows(In), D^2, [ [ In[r, swap[j]] : j in [1..D^2] ] : r in [1..Nrows(In)] ]);
    for i in [1..D] do
        for op in [false, true] do
            ok, why := OreTest(op select Inop else In, D, i, LamMax);
            if ok then
                domok := true; skew := IsSkewPoly(In, D);
                domwhy := Sprintf("lam=%o x%o %o %o", lam, i, op select "A^op" else "A", why);
                break v;
            end if;
        end for;
    end for;
end for;
printf "DOMGEN %o initial_spaces_tried=%o skewpoly=%o\n", label, ntried, skew;
printf "DOMGENVERDICT %o %o %o (%.1os)\n", label, domok select (skew select "NOETHERIAN_DOMAIN_BY_SKEWPOLY_DEGENERATION" else "NOETHERIAN_DOMAIN_BY_ORE_DEGENERATION") else "DOM_FAIL", domwhy, Realtime(tG);
quit;
