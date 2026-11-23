// final1122/hopf: the bi-Galois object GL_m(e,f) of Huang-Nguyen-Vashaw-Veerapen-Wang (arXiv 2507.05612, (2.5)).
// e in U^{(x)m} (dim p), f in V^{(x)m} (dim q), given as associative arrays  [i1,...,im] -> coefficient.
// Thm 3.3.5: for e Koszul AS-regular and f nondegenerate twisted, GL_m(e,f) = 0  =>  A(f,2) NOT Koszul AS-regular.
// GB reaching 1 is an exact proof of vanishing (over the coefficient field K).
function GLmRels(K, m, p, q, e, f)
    // generators: a_{j,i} (p x q), b_{i,j} (q x p), D, Di
    n := 2*p*q + 2;
    F := FreeAlgebra(K, n);
    a := func< j, i | F.((j-1)*q + i) >;            // A = (a_ij), 1<=j<=p, 1<=i<=q
    b := func< i, j | F.(p*q + (i-1)*p + j) >;      // B = (b_ij), 1<=i<=q, 1<=j<=p
    D := F.(n-1); Di := F.n;
    rels := [ D*Di - 1, Di*D - 1 ];
    // sum_i f_{i1..im} a_{j1 i1} ... a_{jm im} = e_{j1..jm} D^-1
    for J in CartesianPower([1..p], m) do
        r := F!0;
        for I in Keys(f) do r +:= f[I] * &*[ a(J[k], I[k]) : k in [1..m] ]; end for;
        ej := IsDefined(e, [ J[k] : k in [1..m] ]) select e[[ J[k] : k in [1..m] ]] else K!0;
        Append(~rels, r - ej*Di);
    end for;
    // sum_i e_{i1..im} b_{jm im} ... b_{j1 i1} = f_{j1..jm} D
    for J in CartesianPower([1..q], m) do
        r := F!0;
        for I in Keys(e) do r +:= e[I] * &*[ b(J[m+1-k], I[m+1-k]) : k in [1..m] ]; end for;
        fj := IsDefined(f, [ J[k] : k in [1..m] ]) select f[[ J[k] : k in [1..m] ]] else K!0;
        Append(~rels, r - fj*D);
    end for;
    // BA = I_q
    for i in [1..q] do for k in [1..q] do
        Append(~rels, &+[ b(i, j)*a(j, k) : j in [1..p] ] - (i eq k select 1 else 0));
    end for; end for;
    return F, [ r : r in rels | r ne 0 ];
end function;

function SignPot(K, m)   // superpotential of the polynomial ring in m variables: sum sgn(s) x_s(1)...x_s(m)
    e := AssociativeArray();
    for s in Sym(m) do e[[ i^s : i in [1..m] ]] := K!Sign(s); end for;
    return e;
end function;

// HopfTest: degree-bounded GB; returns "VANISHES" if 1 is in the GB, else "NONZERO_UPTO_d" with GB size
function HopfTest(K, m, p, q, e, f, dmax)
    F, rels := GLmRels(K, m, p, q, e, f);
    t0 := Cputime();
    for d in [m+1..dmax] do
        G := GroebnerBasis(rels, d);
        if exists{ g : g in G | g eq F!1 } then
            return "VANISHES", d, #G, Cputime(t0);
        end if;
        printf "  HOPF degree %o: GB size %o (%os)\n", d, #G, Cputime(t0); if assigned GLLOG then Write(GLLOG, Sprintf("degree %o #GB %o %os", d, #G, Cputime(t0))); end if;
    end for;
    return "NO_CONCLUSION", dmax, #G, Cputime(t0);
end function;
