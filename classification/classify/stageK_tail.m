// ---- stage K tail (appended to a stage-C candidate job with DoHilbert := false):
// Koszul certificate at the generic point.  A = T(V)/(R), A^! = T(V*)/(R^perp),
// R^perp = right kernel of the generic relation matrix (pairing x_a^* x_b^* . x_c x_d
// = delta_ac delta_bd).
// NECESSARY conditions (a regular A with D generators and C(D,2) quadratic
// relations has minimal resolution A <- A(-1)^D <- A(-2)^.. <- .. <- A(-D) by
// Gorenstein symmetry, so it is Koszul and A^! = E(A) is Frobenius):
//   a. H_{A^!} = (1+t)^D           -- else DEAD_DUAL_HILBERT;
//   b. A^! Frobenius: the pairings A^!_i x A^!_{D-i} -> A^!_D nondegenerate
//                                   -- else DEAD_DUAL_FROBENIUS.
//   Both from GroebnerBasis(rels!, D+1): exact dims in degree <= D+1 and exact
//   normal forms in degree D.
// SUFFICIENT: for one of the D! variable orders, on A^! or its opposite
// (reversed words), GroebnerBasis(rels!, 3) has only degree-2 elements (the
// degree-3 overlaps resolve => a GB by the diamond lemma) => A^! PBW => A^!
// and A Koszul; with a, b and Smith (Koszul A is AS-Gorenstein iff A^! is
// Frobenius) => CERTIFIED_REGULAR.  Otherwise NOT_PBW (still a candidate).
function StdWords(LMs, n)
    res := [];
    for w in CartesianPower([1..D], n) do
        ws := [w[i] : i in [1..n]]; std := true;
        for lm in LMs do
            l := #lm; if l gt n then continue; end if;
            for st in [1..(n-l+1)] do if ws[st..st+l-1] eq lm then std := false; break; end if; end for;
            if not std then break; end if;
        end for;
        if std then Append(~res, ws); end if;
    end for;
    return res;
end function;

tK := Realtime();
Kmat := KernelMatrix(Transpose(Mg));              // rows v with Mg v^T = 0, i.e. R^perp
nDual := Nrows(Kmat);
printf "KOSZUL %o dual_relations=%o\n", label, nDual;
FAd := FreeAlgebra(Ft, D);
ys := [ FAd.i : i in [1..D] ];
expH := [ Binomial(D, i) : i in [0..D] ] cat [0];
dualRels := func< pm, op | [ &+[ FAd | Kmat[r, j] * (op select ys[pm[(j-1) mod D + 1]] * ys[pm[(j-1) div D + 1]]
                                        else ys[pm[(j-1) div D + 1]] * ys[pm[(j-1) mod D + 1]])
                   : j in [1..D^2] | Kmat[r, j] ne 0 ] : r in [1..nDual] ] >;
// ---- necessary conditions
GB0 := GroebnerBasis(dualRels([1..D], false), D+1);
LM0 := [ ElementToSequence(LeadingMonomial(g)) : g in GB0 ];
B := [ StdWords(LM0, n) : n in [0..D+1] ];
H := [ #B[n+1] : n in [0..D+1] ];
printf "KOSZUL %o dual hilbert %o (%.1os)\n", label, H, Realtime(tK);
kverdict := "";
if H ne expH then
    kverdict := "DEAD_DUAL_HILBERT"; kwhy := Sprintf("hilbert=%o", H);
else
    top := B[D+1][1];
    word := func< w | &*[ FAd | ys[a] : a in w ] >;
    // coefficient of the word top in f (f in normal form)
    coefTop := func< f | &+[ Ft | Coefficients(f)[k] : k in [1..#Monomials(f)]
                             | ElementToSequence(Monomials(f)[k]) eq top ] >;
    for i in [1..D-1] do
        Pm := Matrix(Ft, #B[i+1], #B[D-i+1],
              [ [ coefTop(NormalForm(word(u) * word(v), GB0)) : v in B[D-i+1] ] : u in B[i+1] ]);
        if Rank(Pm) ne #B[i+1] then
            kverdict := "DEAD_DUAL_FROBENIUS"; kwhy := Sprintf("pairing_%o_%o_degenerate", i, D-i); break;
        end if;
    end for;
end if;
// ---- sufficient: a quadratic GB in some order
tried := 0;
if kverdict eq "" then
    kverdict := "NOT_PBW";
    for op in [false, true] do
    for pi in Sym(D) do
        tried +:= 1;
        pm := [ i^pi : i in [1..D] ];
        GBd := GroebnerBasis(dualRels(pm, op), 3);
        if forall{g : g in GBd | Degree(g) eq 2} then
            kverdict := "CERTIFIED_REGULAR"; kwhy := Sprintf("order=%o op=%o", pm, op);
            break op;
        end if;
    end for;
    end for;
end if;
if kverdict eq "NOT_PBW" then kwhy := Sprintf("no quadratic GB in %o orders", tried); end if;
printf "KVERDICT %o %o %o (%.1os, total %.1os)\n", label, kverdict, kwhy, Realtime(tK), Realtime(t0);
quit;
