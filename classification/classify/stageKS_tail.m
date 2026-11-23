// ---- Kodaira-Spencer tail (appended to a stage-C candidate job with DoHilbert := false,
// after the stage-K tail or on its own).  Exact, at the generic point over Ft.
// R = span of NRel independent rows r_i of the generic relation matrix Mg.
// T_A Gr(NRel, V(x)V) = Hom(R, V(x)V / R); lift phi_i := phi(r_i) in V(x)V, so
// Phi in Ft^(NRel*D^2), and Hom(R, R) (Phi_i in R) is the zero class.
//   Zt : Phi with the degree-3 flatness condition: for every syzygy
//        sum sig_ic r_i (x) x_c + sum sig'_ia x_a (x) r_i = 0 (in V^3), the element
//        sum sig_ic phi_i (x) x_c + sum sig'_ia x_a (x) phi_i lies in I_3 = R V + V R.
//        Z = Zt / Hom(R,R) = HH^2(A)_0 cocycles (Koszul complex; contains T_A M_D,
//        the tangent space to {H_A = 1/(1-t)^D} -- flatness in degree 3 is necessary).
//   B  : trivial deformations, delta in gl(V) acting as a derivation: Phi_i = delta(r_i).
//   KS : derivatives d r_i / d tau for every parameter tau of the family (the Ft
//        variables, and the stratum parameters s_j when they live in the base field).
// HH2 = dim Z - dim B, KS rank = dim(B + KS) - dim B (all mod Hom(R,R)).
// KS surjective (dim(B+KS) = dim Z) => GL(V).family is dense in an irreducible
// component of {H_A = 1/(1-t)^D} (A is then a smooth point of it): COMPONENT.
// Otherwise NOT_COMPONENT_TANGENT (tangent space bigger than the family; the
// family may still be a component if M_D is non-reduced/singular there).
tS := Realtime();
w2 := func< a, b | (a-1)*D + b >;
w3 := func< a, b, cc | ((a-1)*D + (b-1))*D + cc >;
// independent rows of Mg
sel := []; Msel := ZeroMatrix(Ft, 0, D^2);
for i in [1..NR] do
    M2 := VerticalJoin(Msel, Submatrix(Mg, i, 1, 1, D^2));
    if Rank(M2) gt #sel then Append(~sel, i); Msel := M2; end if;
    if #sel eq NRel then break; end if;
end for;
rr := [ [ Msel[i, j] : j in [1..D^2] ] : i in [1..NRel] ];
// I_3 spanning set, annihilator L3 (rows l with l . v = 0 on I_3) and syzygies
S3 := ZeroMatrix(Ft, 2*NRel*D, D^3);
row := 0; sidx := [];   // sidx[row] = <i, c, right?>
for i in [1..NRel] do for cc in [1..D] do
    row +:= 1; Append(~sidx, <i, cc, true>);      // r_i (x) x_cc
    for a, b in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(a, b)]; end for;
end for; end for;
for i in [1..NRel] do for a in [1..D] do
    row +:= 1; Append(~sidx, <i, a, false>);      // x_a (x) r_i
    for b, cc in [1..D] do S3[row, w3(a, b, cc)] +:= rr[i][w2(b, cc)]; end for;
end for; end for;
L3 := KernelMatrix(Transpose(S3));                // Nrows = dim A_3
Syz := KernelMatrix(S3);                          // rows sigma with sigma . S3 = 0
printf "KS %o dimA3=%o syzygies=%o (%.1os)\n", label, Nrows(L3), Nrows(Syz), Realtime(tS);
// linear map Phi -> conditions: for unknown (i, (p,q)) and syzygy s, the contribution
// sum over rows of sidx with index i of sigma * L3(e_pq (x) x_c  or  x_a (x) e_pq)
nU := NRel * D^2; nL := Nrows(L3);
Mcond := ZeroMatrix(Ft, nU, Nrows(Syz) * nL);
for s in [1..Nrows(Syz)] do
    for rw in [1..#sidx] do
        sg := Syz[s, rw];
        if sg eq 0 then continue; end if;
        i, cc, right := Explode(sidx[rw]);
        for p, q in [1..D] do
            u := (i-1)*D^2 + w2(p, q);
            col := right select w3(p, q, cc) else w3(cc, p, q);
            for l in [1..nL] do
                if L3[l, col] ne 0 then Mcond[u, (s-1)*nL + l] +:= sg * L3[l, col]; end if;
            end for;
        end for;
    end for;
end for;
dimZt := nU - Rank(Mcond);
// Hom(R,R), B, KS as vectors in Ft^nU
vec := func< phis | &cat phis >;
zero16 := [ Ft!0 : j in [1..D^2] ];
HomRR := [ vec([ k eq i select rr[j] else zero16 : k in [1..NRel] ]) : i, j in [1..NRel] ];
Bv := [];
for p, q in [1..D] do    // delta: x_q -> x_p
    phis := [];
    for i in [1..NRel] do
        ph := zero16;
        for a, b in [1..D] do
            cf := rr[i][w2(a, b)];
            if cf eq 0 then continue; end if;
            if a eq q then ph[w2(p, b)] +:= cf; end if;
            if b eq q then ph[w2(a, p)] +:= cf; end if;
        end for;
        Append(~phis, ph);
    end for;
    Append(~Bv, vec(phis));
end for;
// derivatives: Ft variables, plus the stratum parameters s_j if they sit in the base field F
function DerivS(x, j)
    num := Numerator(x); den := Denominator(x);
    dp := function(f)
        cs := Coefficients(f); ms := Monomials(f);
        return &+[ Parent(f) | Derivative(cs[k], j) * ms[k] : k in [1..#cs] ];
    end function;
    return (Ft!dp(num) * Ft!den - Ft!num * Ft!dp(den)) / Ft!den^2;
end function;
derivs := [ func< x | Derivative(x, k) > : k in [1..Rank(Ft)] ];
if m gt 0 and not (Ft cmpeq F) and Type(BaseRing(Ft)) eq FldFunRat and BaseRing(Ft) cmpeq F then
    derivs cat:= [ func< x | DerivS(x, j) > : j in [1..m] ];
end if;
KSv := [ vec([ [ dd(rr[i][j]) : j in [1..D^2] ] : i in [1..NRel] ]) : dd in derivs ];
rH := Rank(Matrix(Ft, HomRR));
rB := Rank(Matrix(Ft, HomRR cat Bv)) - rH;
rBK := #KSv eq 0 select rB else Rank(Matrix(Ft, HomRR cat Bv cat KSv)) - rH;
dimZ := dimZt - rH;
ksv := rBK eq dimZ select "COMPONENT" else (rBK gt dimZ select "KS_ERROR" else "NOT_COMPONENT_TANGENT");
printf "KSVERDICT %o %o HH2=%o KSrank=%o params=%o dimZ=%o dimB=%o homRR=%o (%.1os)\n",
    label, ksv, dimZ - rB, rBK - rB, #KSv, dimZ, rB, rH, Realtime(tS);
quit;
