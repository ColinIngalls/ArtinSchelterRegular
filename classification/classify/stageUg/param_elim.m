// param_elim.m -- stage C method d) "ELIM": a rational generic point by birational
// changes of coordinates in the c-variables (no toric substitution).
//
// Q is a prime over F = K(s) (or K).  Work over Fc = K1(t) with s_j = t_j^Ls,
// K1 a finite extension of K (start: K1 = K, Ls = 1).  Repeat:
//   E (eliminate): a generator a*x + b with a notin I  ->  x = -b/a, I := I cap k[other];
//   once I = (f) is principal (a hypersurface in the remaining coordinates):
//   S (split): f factors over Fc -> keep one factor (the component is NOT geometrically
//      irreducible: the other factors are its pieces; reported as SPLIT<n>);
//   B (isotropic pair): f = a1*x1^2 + a2*x2^2 + rest, x1 x2 nowhere else, a1 free of x2,
//      a2 free of x1; if -a2/a1 = g^2 then x1 := x1' + g*x2 makes f linear in x2;
//   A (complete the square): f = A x^2 + B x + C  ->  x = (S y - B)/(2A) with
//      B^2 - 4AC = S^2 * Dsf (Dsf squarefree)  ->  f = y^2 - Dsf;
//   U (univariate): f = a y^n + b in one coordinate -> needs an n-th root of -b/a.
// Every step is birational (defined over Fc), so the number of geometric components of
// Q equals that of the final hypersurface.  When B or U need a square / n-th root of a
// constant kappa or of t_j, the whole computation restarts over K1(kappa^(1/n)) and/or
// s_j = t_j^(Ls*M).  When I = 0 the remaining coordinates are free: unwinding the steps
// gives the point over Ft = K1(t_1..t_m, u_1..u_d).  The template's certificate (all
// generators vanish, Jacobian rank dim Q + m) is then checked as for the other methods.

function PE_Setup(K1, Ls, F, m, NC)
    if m gt 0 then
        Fc := RationalFunctionField(K1, m);
        toFc := hom< F -> Fc | [ Fc.j^Ls : j in [1..m] ] >;
    else
        Fc := K1;
        toFc := func< x | K1!x >;
    end if;
    Rc := PolynomialRing(Fc, NC);
    P := PolynomialRing(K1, m + NC);
    return Fc, toFc, Rc, P;
end function;

function PE_ToRc(g, toFc, Rc)
    if g eq 0 then return Rc!0; end if;
    cf, mons := CoefficientsAndMonomials(g);
    return &+[ Rc | toFc(cf[i]) * Monomial(Rc, Exponents(mons[i])) : i in [1..#cf] ];
end function;

function PE_PolyT(q, P, m)
    // a polynomial in t_1..t_m (uni- or multivariate) into P
    if Type(q) eq RngUPolElt then return Evaluate(q, P.1); end if;
    return Evaluate(q, [ P.j : j in [1..m] ]);
end function;

// Rc -> P, multiplied by an element d of K1[t] (returned) that clears the denominators
function PE_ToP(g, Rc, P, m)
    if g eq 0 then return P!0, P!1; end if;
    cf, mons := CoefficientsAndMonomials(g);
    z0 := [ 0 : j in [1..m] ];
    if m eq 0 then
        return &+[ P | cf[i] * Monomial(P, Exponents(mons[i])) : i in [1..#cf] ], P!1;
    end if;
    den := Lcm([ Denominator(x) : x in cf ]);
    res := P!0;
    for i in [1..#cf] do
        res +:= PE_PolyT(Numerator(cf[i] * den), P, m) * Monomial(P, z0 cat Exponents(mons[i]));
    end for;
    return res, PE_PolyT(den, P, m);
end function;

function PE_FromP(p, Fc, Rc, m, NC)
    return Evaluate(p, [ Rc!(Fc.j) : j in [1..m] ] cat [ Rc.k : k in [1..NC] ]);
end function;

function PE_InvolvesC(p, m, NC)
    return exists{ k : k in [1..NC] | Degree(p, m + k) gt 0 };
end function;

// irreducible factors of g in Rc that involve some coordinate (units of Fc dropped)
function PE_Factors(g, Fc, Rc, P, m, NC)
    gp := PE_ToP(g, Rc, P, m);
    return [ <PE_FromP(t[1], Fc, Rc, m, NC), t[2]> : t in Factorization(gp) | PE_InvolvesC(t[1], m, NC) ];
end function;

// square class of 0 ne D in Rc:  D = kappa * prod(odd) * Sq^2 with kappa in K1, odd the
// irreducible factors (in P) of odd multiplicity, Sq in Rc.  Returns kappa, odd, Sq, Dsf
// (= kappa * prod(odd) mapped to Rc).
function PE_SqClass(Dl, Fc, Rc, P, m, NC)
    Dp, d := PE_ToP(Dl, Rc, P, m);
    G := Dp * d;                                   // same square class as Dl
    fac := Factorization(G);
    pr := &*[ P | t[1]^t[2] : t in fac ];
    _, q := IsDivisibleBy(G, pr);
    kappa := MonomialCoefficient(q, P!1);
    odd := [ t[1] : t in fac | IsOdd(t[2]) ];
    Sq := &*[ P | t[1]^(t[2] div 2) : t in fac ];
    // Dl = Dp/d = kappa*prod(odd)*Sq^2/d^2
    SqR := PE_FromP(Sq, Fc, Rc, m, NC) / MonomialCoefficient(PE_FromP(d, Fc, Rc, m, NC), Rc!1);
    Dsf := kappa * &*[ Rc | PE_FromP(o, Fc, Rc, m, NC) : o in odd ];
    return kappa, odd, SqR, Dsf;
end function;

// what is needed for a square root of the class (kappa, odd): "" if it is a square,
// "kappa" / "t" / "kappa+t" if a constant and/or some t_j must be adjoined, "no" if an odd
// factor involves a coordinate or is a non-monomial in t
function PE_RootNeed(kappa, odd, m, NC)
    needT := false;
    for o in odd do
        if PE_InvolvesC(o, m, NC) or #Terms(o) gt 1 then return "no"; end if;
        needT := true;                              // a t_j to an odd power
    end for;
    needK := not IsSquare(kappa);
    return (needK select "kappa" else "") cat (needK and needT select "+" else "") cat (needT select "t" else "");
end function;

// Rc-element (as num, den in Rc) evaluated at coordinate values v in Ft
function PE_Eval(g, v, cmap)
    Ft := Parent(v[1]);
    if g eq 0 then return Ft!0; end if;
    cf, mons := CoefficientsAndMonomials(g);
    res := Ft!0;
    for i in [1..#cf] do
        e := Exponents(mons[i]);
        res +:= cmap(cf[i]) * &*[ Ft | v[k]^e[k] : k in [1..#e] | e[k] gt 0 ];
    end for;
    return res;
end function;

// one run over (K1, Ls).  Returns status "OK" / "EXTEND" / "FAIL" and a record
function PE_Run(Gens, NC, F, m, K1, Ls, dimQ)
    Fc, toFc, Rc, P := PE_Setup(K1, Ls, F, m, NC);
    I := ideal< Rc | [ PE_ToRc(g, toFc, Rc) : g in Gens ] >;
    live := [1..NC];
    steps := [];
    pieces := 1; lastA := false; nA := 0; tlog := [];
    for iter in [1..80] do
        GB := [ g : g in GroebnerBasis(I) | g ne 0 ];
        if #GB eq 0 then break; end if;
        if #GB eq 1 then
            fac := PE_Factors(GB[1], Fc, Rc, P, m, NC);
            if #fac eq 0 then return "FAIL", <"unit hypersurface">; end if;
            if #fac gt 1 then
                pieces *:= #fac;
                _, i := Min([ TotalDegree(t[1]) : t in fac ]);
                Append(~tlog, Sprintf("S%o", #fac));
                I := ideal< Rc | fac[i][1] >;
                continue;
            end if;
            I := ideal< Rc | fac[1][1] >;
            GB := [ fac[1][1] ];
        end if;
        // E: a generator linear in some coordinate, coefficient not in I
        best := <>; bs := 10^9;
        for g in GB do
            for k in live do
                if Degree(g, k) eq 1 then
                    a := Coefficient(g, k, 1);
                    if NormalForm(a, I) ne 0 then
                        sc := 1000 * TotalDegree(a) + #Terms(a) + #Terms(g);
                        if sc lt bs then bs := sc; best := <k, a, Coefficient(g, k, 0)>; end if;
                    end if;
                end if;
            end for;
        end for;
        if bs lt 10^9 then
            k := best[1];
            Append(~steps, <"E", k, best[2], best[3]>);
            Exclude(~live, k);
            I := EliminationIdeal(I, { Rc.j : j in live });
            lastA := false;
            continue;
        end if;
        if #GB gt 1 then return "FAIL", <Sprintf("%o leftover generators", #GB)>; end if;
        f := GB[1];
        vars := [ k : k in live | Degree(f, k) gt 0 ];
        // U: one coordinate left in f
        if #vars eq 1 then
            k := vars[1]; n := Degree(f, k);
            if #Terms(f) ne 2 or Coefficient(f, k, 0) eq 0 then
                return "FAIL", <Sprintf("univariate leftover %o", f)>;
            end if;
            rho := -MonomialCoefficient(Coefficient(f, k, 0), Rc!1) / LeadingCoefficient(Coefficient(f, k, n));
            // rho = kappa * prod t_j^e_j required
            if m gt 0 then
                nu := Numerator(rho); de := Denominator(rho);
                if #Terms(nu) ne 1 or #Terms(de) ne 1 then return "FAIL", <"univariate leftover, non-monomial constant">; end if;
                ee := [ Degree(nu, j) - Degree(de, j) : j in [1..m] ];
                kappa := K1!(LeadingCoefficient(nu) / LeadingCoefficient(de));
            else
                ee := []; kappa := K1!rho;
            end if;
            X := PolynomialRing(K1).1;
            ff := Factorization(X^n - kappa);
            _, i := Min([ Degree(t[1]) : t in ff ]);
            M := Lcm([ n div Gcd(n, e) : e in ee | e ne 0 ] cat [1]);
            if Degree(ff[i][1]) eq 1 and M eq 1 then
                return "FAIL", <"univariate leftover should have split">;
            end if;
            return "EXTEND", < Degree(ff[i][1]) gt 1 select ff[i][1] else X, M, Sprintf("U%o", n) >;
        end if;
        // H: binary binomial a*x1^n + b*x2^n (a, b in Fc): x1 = u*x2 leaves a*u^n + b (then U)
        if #vars eq 2 and #Terms(f) eq 2 then
            k1 := vars[1]; k2 := vars[2]; n := Degree(f, k1);
            if Degree(f, k2) eq n and IsHomogeneous(f) and Coefficient(f, k1, n) * Rc.k1^n + Coefficient(f, k2, n) * Rc.k2^n eq f then
                Append(~steps, <"C", k1, Rc.k1 * Rc.k2, Rc!1>);
                I := ideal< Rc | Coefficient(f, k1, n) * Rc.k1^n + Coefficient(f, k2, n) >;
                Append(~tlog, "H"); lastA := false;
                continue;
            end if;
        end if;
        // pairs for B: coordinates occurring only as x^2 * (coefficient)
        sqv := [ k : k in vars | Degree(f, k) eq 2 and Coefficient(f, k, 1) eq 0 ];
        bsq := <>; bext := <>; bextScore := 10^9;
        pairs := [ <i1, i2> : i2 in [1..#sqv], i1 in [1..#sqv] | i1 lt i2 ];
        for pr in pairs do
            if #bsq gt 0 then break; end if;
            i1 := pr[1]; i2 := pr[2];
            k1 := sqv[i1]; k2 := sqv[i2];
            a1 := Coefficient(f, k1, 2); a2 := Coefficient(f, k2, 2);
            if Degree(a1, k2) gt 0 or Degree(a2, k1) gt 0 then continue; end if;
            // -a2/a1 has the square class of -a1*a2
            kappa, odd, SqR, _ := PE_SqClass(-a1 * a2, Fc, Rc, P, m, NC);
            need := PE_RootNeed(kappa, odd, m, NC);
            if need eq "" then
                _, rk := IsSquare(kappa);
                // g = sqrt(-a2/a1) = rk*SqR/a1
                bsq := <k1, k2, rk * SqR, a1>;
            elif need ne "no" then
                sc := need eq "kappa" select 1 else (need eq "t" select 2 else 3);
                if sc lt bextScore then bextScore := sc; bext := <kappa, #odd gt 0, need>; end if;
            end if;
        end for;
        if #bsq gt 0 then
            k1 := bsq[1]; k2 := bsq[2]; gn := bsq[3]; gd := bsq[4];
            // x1_old = x1 + (gn/gd) x2 = (gd*x1 + gn*x2)/gd
            Append(~steps, <"C", k1, gd * Rc.k1 + gn * Rc.k2, gd>);
            // f = a1*x1^2 + rest: gd^2 * f(x1_old) = a1*(gd*x1 + gn*x2)^2 + gd^2*rest
            fn := Coefficient(f, k1, 2) * (gd * Rc.k1 + gn * Rc.k2)^2 + gd^2 * Coefficient(f, k1, 0);
            fac := [ t : t in PE_Factors(fn, Fc, Rc, P, m, NC) | not IsDivisibleBy(gd, t[1]) ];
            if #fac ne 1 then return "FAIL", <"B step: unexpected factors">; end if;
            I := ideal< Rc | fac[1][1] >;
            Append(~tlog, "B"); lastA := false;
            continue;
        end if;
        if #bext gt 0 and lastA then
            X := PolynomialRing(K1).1;
            return "EXTEND", < Position(bext[3], "kappa") gt 0 select X^2 - bext[1] else X, bext[2] select 2 else 1, "B" >;
        end if;
        // A: complete the square in the coordinate giving the simplest Dsf
        best := <>; bs := 10^9;
        if nA lt 4 then
            for k in vars do
                if Degree(f, k) ne 2 then continue; end if;
                A := Coefficient(f, k, 2); B := Coefficient(f, k, 1); C := Coefficient(f, k, 0);
                Dl := B^2 - 4 * A * C;
                if Dl eq 0 then continue; end if;
                _, _, SqR, Dsf := PE_SqClass(Dl, Fc, Rc, P, m, NC);
                sc := #Terms(Dsf) * 100 + TotalDegree(Dsf);
                if sc lt bs then bs := sc; best := <k, A, B, SqR, Dsf>; end if;
            end for;
        end if;
        if #best gt 0 then
            k := best[1];
            Append(~steps, <"C", k, best[4] * Rc.k - best[3], 2 * best[2]>);
            I := ideal< Rc | Rc.k^2 - best[5] >;
            Append(~tlog, "A"); lastA := true; nA +:= 1;
            continue;
        end if;
        if #bext gt 0 then
            X := PolynomialRing(K1).1;
            return "EXTEND", < Position(bext[3], "kappa") gt 0 select X^2 - bext[1] else X, bext[2] select 2 else 1, "B" >;
        end if;
        return "FAIL", <Sprintf("stuck at %o (%o terms, degree %o)", f, #Terms(f), TotalDegree(f))>;
    end for;
    if #live ne dimQ then return "FAIL", <Sprintf("%o free coordinates, dim %o", #live, dimQ)>; end if;
    return "OK", < Fc, Rc, live, steps, pieces, tlog >;
end function;

// d) driver: returns ok, Ft, pt, sImg, zImg, params, need, methodString
function ParamElim(Gens, NC, F, K, m, z, dimQ, label)
    K1 := K; Ls := 1; exts := [];
    for round in [1..4] do
        st, rec := PE_Run(Gens, NC, F, m, K1, Ls, dimQ);
        if st eq "FAIL" then
            printf "[%o] ELIM: FAIL (extensions %o, Ls = %o): %o\n", label, exts, Ls, rec[1];
            return false, 0, 0, 0, 0, 0, 0, "";
        elif st eq "EXTEND" then
            g := rec[1]; M := rec[2];
            if Degree(g) gt 1 then K1 := ext< K1 | g >; Append(~exts, Sprint(g)); end if;
            Ls *:= M;
            printf "[%o] ELIM: %o needs a root: adjoin %o, Ls -> %o; restarting\n", label, rec[3], g, Ls;
            continue;
        end if;
        Fc, Rc, live, steps, pieces, tlog := Explode(rec);
        Ft := RationalFunctionField(K1, m + #live);
        cmap := m gt 0 select hom< Fc -> Ft | [ Ft.j : j in [1..m] ] > else func< x | Ft!x >;
        v := [ Ft!0 : k in [1..NC] ];
        for i in [1..#live] do v[live[i]] := Ft.(m + i); end for;
        for i in [#steps..1 by -1] do
            s := steps[i];
            if s[1] eq "E" then
                v[s[2]] := -PE_Eval(s[4], v, cmap) / PE_Eval(s[3], v, cmap);
            else
                v[s[2]] := PE_Eval(s[3], v, cmap) / PE_Eval(s[4], v, cmap);
            end if;
        end for;
        meth := "ELIM";
        if #exts gt 0 or Ls gt 1 then meth cat:= Sprintf("_EXT[%o;s=t^%o]", #exts gt 0 select Join(exts, ",") else "", Ls); end if;
        if pieces gt 1 then meth cat:= Sprintf("_SPLIT%o", pieces); end if;
        printf "[%o] ELIM: %o steps (%o eliminations, transforms %o), %o free\n", label, #steps,
            #[ s : s in steps | s[1] eq "E" ], tlog, #live;
        return true, Ft, v, [ Ft.j^Ls : j in [1..m] ], Ft!(K1!z), [1..m + #live], dimQ + m, meth;
    end for;
    printf "[%o] ELIM: too many field extensions\n", label;
    return false, 0, 0, 0, 0, 0, 0, "";
end function;
