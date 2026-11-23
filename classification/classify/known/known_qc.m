// known_qc.m (run in ~/scratch/classify/known on m2box): for every algebra of the Bhatoy-Ingalls repo list (alglist.m),
// at a random parameter point: Nakayama automorphism in the GIVEN basis (diagonal?), graded skew Clifford test
// (qc_lib.m) in the given basis and in a Nakayama EIGENBASIS (over the splitting field of its char. poly).
// Output: KQC <name> given=<qc> nak_diagonal_in_given=<b> eigen=<diagonalisable|NOT_diagonalisable|...> eig_qc=<qc> | info
SetQuitOnError(false);
SetColumns(0);
load "Algebras.m";
load "alglist.m";
D := 4;
w2 := func< a, b | (a-1)*D + b >;
load "../nakayama_lib.m";
load "../qc_lib.m";
if not assigned KQSEED then KQSEED := 1; end if;
if Type(KQSEED) eq MonStgElt then KQSEED := StringToInteger(KQSEED); end if;
SetSeed(KQSEED);

function IsBaseField(K) return Type(K) in {FldRat, FldNum, FldCyc, FldQuad}; end function;
function SpecB(f, pt)
    K := Parent(f);
    if IsBaseField(K) then return f; end if;
    num := Numerator(f); den := Denominator(f); R := Parent(num);
    if Type(R) eq RngUPol then a := Evaluate(num, pt[1]); b := Evaluate(den, pt[1]);
    else a := Evaluate(num, pt[1..Rank(R)]); b := Evaluate(den, pt[1..Rank(R)]); end if;
    error if b eq 0, "zero denominator";
    return a/b;
end function;
function Transform(Rm, Q)   // relations in the basis y with x = Q y
    KF := BaseRing(Rm);
    return Matrix(KF, Nrows(Rm), D^2, [ Eltseq(Transpose(Q) * Matrix(KF, D, D, [ Rm[r, j] : j in [1..D^2] ]) * Q) : r in [1..Nrows(Rm)] ]);
end function;

procedure Run(name, alg)
    F := alg[2]; K := CoefficientRing(F);
    ngens := IsBaseField(K) select 0 else Rank(Parent(Numerator(K!1)));
    pt := [ Random([-97..97]) / Random([2..53]) : i in [1..Max(ngens, 1)] ];
    pt := [ x eq 0 select 3/7 else x : x in pt ];
    rows := []; B := false;
    for r in alg[3] do
        v := [* *];
        cs := Coefficients(r); ms := Monomials(r);
        row := [* 0 : t in [1..D^2] *];
        for k in [1..#cs] do
            w := ElementToSequence(ms[k]);
            if #w ne 2 then printf "KQC %o NONQUADRATIC\n", name; return; end if;
            c := SpecB(cs[k], pt);
            if B cmpeq false then B := Parent(c); end if;
            row[w2(w[1], w[2])] := row[w2(w[1], w[2])] + c;
        end for;
        Append(~rows, row);
    end for;
    Rm := Matrix(B, #rows, D^2, [ [ B!x : x in row ] : row in rows ]);
    Rm := EchelonForm(Rm); Rm := Submatrix(Rm, 1, 1, Rank(Rm), D^2);
    if Nrows(Rm) ne 6 then printf "KQC %o RANK_%o\n", name, Nrows(Rm); return; end if;
    okN, S := Nakayama(Rm);
    if not okN then printf "KQC %o NAKAYAMA_FAILED %o\n", name, S; return; end if;
    gq, ginfo := QCTest(Rm);
    // Nakayama eigenbasis
    cp := CharacteristicPolynomial(S);
    L := Type(B) eq FldRat or IsBaseField(B) select SplittingField(cp) else B;
    SL := ChangeRing(S, L);
    ev := Roots(ChangeRing(cp, L));
    vecs := [];
    for r in ev do
        E := KernelMatrix(Transpose(SL - r[1] * IdentityMatrix(L, D)));   // rows v with SL v^T = lam v^T
        vecs cat:= [ E[i] : i in [1..Nrows(E)] ];
    end for;
    rep := exists{ r : r in ev | r[2] gt 1 };
    if #vecs ne D then
        printf "KQC %o given=%o nak_diagonal_in_given=%o eigen=NOT_diagonalisable | given: %o\n", name, gq, IsDiagonal(S), ginfo;
        return;
    end if;
    P := Matrix(L, D, D, [ [ vecs[k][i] : k in [1..D] ] : i in [1..D] ]);   // columns = eigenvectors
    Q := Transpose(P)^-1;                                                  // y_k = sum_i P[i,k] x_i  =>  x = Q y
    RmL := Transform(ChangeRing(Rm, L), Q);
    RmL := EchelonForm(RmL); RmL := Submatrix(RmL, 1, 1, 6, D^2);
    ok2, S2 := Nakayama(RmL);
    eqc, einfo := QCTest(RmL);
    printf "KQC %o given=%o nak_diagonal_in_given=%o eigen=diagonalisable%o check_diag=%o eig_qc=%o field_deg=%o | given: %o | eig: %o\n",
        name, gq, IsDiagonal(S), rep select "(repeated)" else "", ok2 and IsDiagonal(S2), eqc,
        Type(L) eq FldRat select 1 else Degree(L), ginfo, einfo;
end procedure;

for pr in AllAlgs do
    try
        Run(pr[1], pr[2]);
    catch e
        printf "KQC %o ERROR %o\n", pr[1], e`Object;
    end try;
end for;
printf "KQCDONE\n";
quit;
