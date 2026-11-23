// ---- UNIPOTENT TWIST block (final1122 item 2): over Ft (generic point, exact) compute Der(A)_0 =
// { X : (X(x)1 + 1(x)X) R in R }, take its trace-free part N (must be nilpotent, N^2 = 0), G = exp(TWT N) = 1 + TWT N,
// and replace A by its Zhang twist A^G: relations sum c_ab x_a G^-1(x_b).  Coefficient rows v (index (a-1)D+b) transform
// as v -> v Transpose(Kron(I, G^-1)).  Asserts: G is an automorphism ((G(x)G) R = R).
IdF := IdentityMatrix(Ft, D);
Ann := KernelMatrix(Transpose(Mg));                 // rows y with Mg y^T = 0
cols := [];
for p, q in [1..D] do
    Ep := ZeroMatrix(Ft, D, D); Ep[p, q] := 1;
    KX := KroneckerProduct(Ep, IdF) + KroneckerProduct(IdF, Ep);
    Append(~cols, Eltseq(Mg * Transpose(KX) * Transpose(Ann)));
end for;
DerK := KernelMatrix(Matrix(Ft, cols));
printf "UTWIST %o dim Der(A)_0 over Ft = %o\n", label, Nrows(DerK);
Nm := ZeroMatrix(Ft, D, D); found := false;
for k in [1..Nrows(DerK)] do
    X := Matrix(Ft, D, D, Eltseq(DerK[k]));
    X0 := X - ScalarMatrix(Ft, D, Trace(X) / D);
    if not IsZero(X0) then Nm := X0; found := true; break; end if;
end for;
assert found and IsZero(Nm^2);
printf "UTWIST %o N = %o (N^2 = 0)\n", label, Eltseq(Nm);
G := IdF + Ft!TWT * Nm; Gi := IdF - Ft!TWT * Nm;
Mg2 := Mg * Transpose(KroneckerProduct(G, G));
twaut := Rank(VerticalJoin(Mg, Mg2)) eq Rank(Mg);
printf "UTWIST %o t=%o automorphism=%o\n", label, TWT, twaut;
assert twaut;
Mg := Mg * Transpose(KroneckerProduct(IdF, Gi));
Eg := EchelonForm(Mg);
printf "UTWIST %o twisted relation matrix rank %o\n", label, Rank(Mg);
