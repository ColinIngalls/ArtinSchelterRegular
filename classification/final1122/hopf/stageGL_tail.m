// final1122/hopf: bi-Galois non-regularity test [HNVVW, arXiv:2507.05612, Thm 3.3.5] at an exact point.
// Needs: label, Ft, Mg (NR x 16 over Ft, rank NRel) at an exact point (spec_block.m), GLP (prime lower bound), GLDMAX.
// f := spanning vector of R(x)V(x)V cap V(x)R(x)V cap V(x)V(x)R  ( = (A^!_4)^* ).  Checks: dim 1, nondegenerate,
// d^2(kf) = R (so A = A(f,2)).  Then GL_4(e_poly, f) over GF(p) via a degree-1 prime of Ft (a SCREEN; exact rerun if 1 appears).
load "../final1122/hopf/glmef_lib.m";
Rb := EchelonForm(Mg); Rb := Matrix(Ft, [ Eltseq(Rb[i]) : i in [1..NRel] ]);
// reduction map Ft -> GF(p)
if Type(Ft) eq FldRat then
    p := NextPrime(GLP); kp := GF(p); red := func< x | kp!x >;
else
    Fa := AbsoluteField(Ft); OF := Integers(Fa); p := GLP; found := false;
    while not found do
        p := NextPrime(p);
        for P in Decomposition(OF, p) do
            if Degree(P[1]) eq 1 then PP := P[1]; found := true; break; end if;
        end for;
    end while;
    kres, mres := ResidueClassField(OF, PP); kp := GF(p); assert #kres eq p;
    red := function(x)
        x := Fa!x; d := Denominator(x); xn := OF!(d*x);
        return kp!Integers()!(mres(xn)) / kp!Integers()!(mres(OF!d));
    end function;
end if;
Rp := Matrix(kp, NRel, 16, [ red(x) : x in Eltseq(Rb) ]);
error if Rank(Rp) ne NRel, "bad reduction";
V4 := VectorSpace(kp, 256);
idx := func< w | ((w[1]-1)*4 + w[2]-1)*16 + (w[3]-1)*4 + w[4] >;
function Emb(pos)   // r in slot pos (1,2,3) of V^(x)4
    vs := [];
    for i in [1..NRel] do for k in [1..4] do for l in [1..4] do
        v := V4!0;
        for a in [1..4] do for b in [1..4] do
            c := Rp[i, (a-1)*4 + b]; if c eq 0 then continue; end if;
            w := pos eq 1 select [a,b,k,l] else (pos eq 2 select [k,a,b,l] else [k,l,a,b]);
            v[idx(w)] +:= c;
        end for; end for;
        Append(~vs, v);
    end for; end for; end for;
    return sub< V4 | vs >;
end function;
W := Emb(1) meet Emb(2) meet Emb(3);
printf "GLPOT %o p=%o dim(R V V cap V R V cap V V R)=%o\n", label, p, Dimension(W);
if Dimension(W) ne 1 then printf "GLVERDICT %o NOT_APPLICABLE dimW=%o\n", label, Dimension(W); quit; end if;
fv := Basis(W)[1];
f := AssociativeArray();
for w in CartesianPower([1..4], 4) do c := fv[idx([w[1],w[2],w[3],w[4]])]; if c ne 0 then f[[w[1],w[2],w[3],w[4]]] := c; end if; end for;
// nondegenerate: the 4 left contractions (nu (x) id^3)(f) independent
C1 := Matrix(kp, 4, 64, [ [ fv[(i-1)*64 + j] : j in [1..64] ] : i in [1..4] ]);
// d^2(kf): contractions by nu1 (x) nu2 on the left -> 16 vectors in V(x)V
C2 := Matrix(kp, 16, 16, [ [ fv[(i-1)*16 + j] : j in [1..16] ] : i in [1..16] ]);
sameR := Rank(VerticalJoin(C2, Rp)) eq NRel and Rank(C2) eq NRel;
printf "GLPOT %o nondegenerate=%o rank(d^2 f)=%o d^2f=R:%o #terms=%o\n", label, Rank(C1) eq 4, Rank(C2), sameR, #Keys(f);
if Rank(C1) ne 4 or not sameR then printf "GLVERDICT %o NOT_APPLICABLE\n", label; quit; end if;
e := SignPot(kp, 4);
v, d, n, t := HopfTest(kp, 4, 4, 4, e, f, GLDMAX);
printf "GLVERDICT %o %o field=GF(%o) degree=%o #GB=%o time=%os\n", label, v eq "VANISHES" select "GL_ZERO_NOT_REGULAR_MODP" else "NO_1_UP_TO_DEGREE", p, d, n, t;
quit;
