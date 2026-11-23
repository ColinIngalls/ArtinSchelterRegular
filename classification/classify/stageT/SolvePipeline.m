/* ================================================================
   SolvePipeline.m -- shared toric-solve + t-space linear-elimination
   engine, factored out of the per-case Sep16 templates (which used to
   embed an identical copy of all of this). `load` this instead of
   defining these functions inline.

   Pipeline (per primary component, after Stage E's linear-elimination
   on the ORIGINAL c[z] generators has already run in the caller):

     Stage F (toric solve, SolveComponentFull): repeatedly kill
     single-variable monomial generators (forces that c[z]=0), then
     use the Smith Normal Form of the binomial-relation exponent
     lattice to introduce toric parameters t_1..t_m and express every
     surviving c[z] as coeff * monomial(t). If the Smith form ever
     finds an invariant factor > 1 (torsion), that contradicts the
     component being geometrically irreducible (already checked
     upstream) -- rather than silently adjoining a root of unity as
     the Sep16 originals did, this now saves a checkpoint and errors,
     since that would mean a real bug, not a legitimate outcome.

     Stage G (ResolveResidualViaLinearTi, new): SolveComponentFull can
     return STUCK with leftover (>=3-term) relations. Rather than only
     handling the special case of exactly one leftover relation that
     happens to be linear in one of the ORIGINAL c[z] variables (the
     old escape hatch), this rewrites every leftover relation as an
     honest element of the rational function field Ft = Frac(kk[t_1..
     t_m]) and iterates: whenever ANY leftover relation is linear in
     some t_i (of the form A(other t's)*t_i + B(other t's) = 0, with A
     and B not involving t_i), eliminate t_i = -B/A everywhere (every
     other coeffOf[z] and every other leftover relation) via a genuine
     field homomorphism Ft -> Ft_new (one fewer variable), and repeat.
     Stops (SOLVED) once no leftover relations remain, or (STUCK, with
     a checkpoint saved) once no leftover relation is linear in any
     remaining t_i.
   ================================================================ */

function StdVec(n, i)
    return [ (j eq i) select 1 else 0 : j in [1..n] ];
end function;

function ExponentsOfBinomial(g, varNames)
    mons := Monomials(g);
    error if #mons ne 2, "ExponentsOfBinomial: expected exactly 2 terms, got", #mons;
    e1 := [Degree(mons[1], v) : v in varNames];
    e2 := [Degree(mons[2], v) : v in varNames];
    return [e1[i] - e2[i] : i in [1..#varNames]];
end function;

function SolveToricSystem(binomialExpDiffs, varNames)
    n := #varNames;
    M := Matrix(Integers(), #binomialExpDiffs, n, binomialExpDiffs);
    D, U, V := SmithForm(M);
    diag := [D[i,i] : i in [1..Min(Nrows(D),Ncols(D))] | D[i,i] ne 0];
    rank := #diag;
    nullity := n - rank;
    kernelBasis := [[V[i,rank+j] : i in [1..n]] : j in [1..nullity]];
    invariantFactors := [d : d in diag | d gt 1];
    printf "    ToricSolver: %o equations, %o variables, rank %o, nullity %o\n",
        #binomialExpDiffs, n, rank, nullity;
    if #invariantFactors gt 0 then
        printf "      invariant factors > 1: %o\n", invariantFactors;
    else
        printf "      all invariant factors are 1 -- no roots needed\n";
    end if;
    return rank, nullity, kernelBasis, invariantFactors;
end function;

function RelCoeffOfBinomial(g)
    coefs := Coefficients(g);
    return -coefs[2]/coefs[1];
end function;

/* SNFRound -- MODIFIED from the Sep16 originals: an invariant factor > 1
   (torsion) used to be handled by adjoining a root of unity / algebraic
   extension of kkCur. Since every component reaching this point has
   already passed GeometricallyIrreducibleTest, torsion here would mean
   the toric lattice genuinely splits into several sheets -- contradicting
   irreducibility. That can only be a bug upstream, so this now reports it
   via the extra `torsionDi` return value (0 = none, else the offending
   invariant factor) instead of silently continuing over an extended
   field. Magma's `save` is a top-level-only statement (illegal inside any
   function/procedure body -- confirmed empirically, 2026-09-17), so the
   actual checkpoint-and-error on torsion has to happen in the caller's
   top-level script, not here. */
function SNFRound(rows, relCoeffs, curFreeCount, kkCur, label)
    M := Matrix(Integers(), #rows, curFreeCount, rows);
    D, U, W := SmithForm(M);
    r := Rank(D);
    newFree := curFreeCount - r;
    concreteVal := [];
    for i in [1..r] do
        di := Integers()!D[i][i];
        if di ne 1 then
            return [], 0, kkCur, di;
        end if;
        val := kkCur!1;
        for j in [1..#rows] do
            val := val * (kkCur!relCoeffs[j])^(Integers()!U[i][j]);
        end for;
        Append(~concreteVal, val);
    end for;
    oldVarExpr := [];
    for i in [1..curFreeCount] do
        coeff := kkCur!1;
        for j in [1..r] do
            e := Integers()!W[i][j];
            if e ne 0 then coeff := coeff * concreteVal[j]^e; end if;
        end for;
        expVec := [Integers()!W[i][r+k] : k in [1..newFree]];
        Append(~oldVarExpr, <coeff, expVec>);
    end for;
    return oldVarExpr, newFree, kkCur, 0;
end function;

procedure ComposeCoeffOf(~coeffOf, liveList, oldVarExpr, curFreeCount, newFree, kkCur)
    for z in liveList do
        old := coeffOf[z];
        newCoeff := kkCur!(old[1]);
        newExp := [0 : k in [1..newFree]];
        for i in [1..curFreeCount] do
            e := old[2][i];
            if e ne 0 then
                ov := oldVarExpr[i];
                newCoeff := newCoeff * ov[1]^e;
                newExp := [newExp[k] + e*ov[2][k] : k in [1..newFree]];
            end if;
        end for;
        coeffOf[z] := <newCoeff, newExp>;
    end for;
end procedure;

function EvalUnderCoeffOf(g, coeffOf, nKp, freeCount, kkCur)
    mons := Monomials(g);
    coefs := Coefficients(g);
    terms := AssociativeArray();
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        accCoeff := kkCur!coefs[idx];
        accExp := [0 : i in [1..freeCount]];
        for z in [1..nKp] do
            if e[z] gt 0 and IsDefined(coeffOf, z) then
                cz := coeffOf[z];
                accCoeff := accCoeff * cz[1]^e[z];
                accExp := [accExp[i] + e[z]*cz[2][i] : i in [1..freeCount]];
            end if;
        end for;
        key := Sprint(accExp);
        if IsDefined(terms, key) then
            old := terms[key];
            terms[key] := <old[1] + accCoeff, accExp>;
        else
            terms[key] := <accCoeff, accExp>;
        end if;
    end for;
    result := [];
    for k in Keys(terms) do
        t := terms[k];
        if t[1] ne 0 then Append(~result, t); end if;
    end for;
    return result;
end function;

function SolveComponentFull(gensIn, nKp, kkp, Rcp, label)
    printf "  [%o] toric-solving...\n", label;
    curGens := [g : g in gensIn | g ne 0];
    live := {1..nKp};
    repeat
        changed := false;
        killedThisPass := {};
        for g in curGens do
            if #Monomials(g) eq 1 then
                e := Exponents(Monomials(g)[1]);
                supp := [i : i in [1..nKp] | e[i] gt 0];
                if #supp eq 1 and (supp[1] in live) then
                    Include(~killedThisPass, supp[1]);
                end if;
            end if;
        end for;
        if #killedThisPass gt 0 then
            for z in killedThisPass do Exclude(~live, z); end for;
            images := [ (i in live) select Rcp.i else Rcp!0 : i in [1..nKp] ];
            phi := hom<Rcp -> Rcp | images>;
            curGens := [phi(g) : g in curGens];
            curGens := [g : g in curGens | g ne 0];
            changed := true;
        end if;
    until not changed;

    liveList := Sort(SetToSequence(live));
    binGens := [g : g in curGens | #Monomials(g) eq 2];
    higherGens := [g : g in curGens | #Monomials(g) ge 3];
    ambigGens := [g : g in curGens | #Monomials(g) eq 1];
    higherGens cat:= ambigGens;

    coeffOf := AssociativeArray();
    curFreeCount := #liveList;
    kkCur := kkp;
    for idx in [1..#liveList] do
        z := liveList[idx];
        coeffOf[z] := <kkCur!1, StdVec(curFreeCount, idx)>;
    end for;

    if #binGens gt 0 then
        varSeq := [Rcp.z : z in liveList];
        expDiffs := [ExponentsOfBinomial(g, varSeq) : g in binGens];
        relCs := [RelCoeffOfBinomial(g) : g in binGens];
        _,_,_,_ := SolveToricSystem(expDiffs, varSeq);
        oldVarExpr, newFree, kkCur, torsionDi := SNFRound(expDiffs, relCs, curFreeCount, kkCur, label);
        if torsionDi ne 0 then
            return "TORSION", coeffOf, liveList, curFreeCount, kkCur, [], torsionDi;
        end if;
        ComposeCoeffOf(~coeffOf, liveList, oldVarExpr, curFreeCount, newFree, kkCur);
        curFreeCount := newFree;
    end if;

    if #higherGens eq 0 then
        printf "  [%o] SOLVED (%o free parameter(s))\n", label, curFreeCount;
        return "SOLVED", coeffOf, liveList, curFreeCount, kkCur, [], 0;
    end if;

    pending := higherGens;
    for roundNum in [1..20] do
        results := [<g, EvalUnderCoeffOf(g, coeffOf, nKp, curFreeCount, kkCur)> : g in pending];
        if #[r : r in results | #r[2] eq 1] gt 0 then
            printf "  [%o] INFEASIBLE\n", label;
            return "INFEASIBLE", coeffOf, liveList, curFreeCount, kkCur, [], 0;
        end if;
        stillHigher := [r[1] : r in results | #r[2] ge 3];
        newBinomial := [r[2] : r in results | #r[2] eq 2];
        if #stillHigher eq 0 then
            printf "  [%o] SOLVED after %o extra round(s) (%o free parameter(s))\n", label, roundNum, curFreeCount;
            return "SOLVED", coeffOf, liveList, curFreeCount, kkCur, [], 0;
        end if;
        if #newBinomial eq 0 then
            printf "  [%o] STUCK after toric solve (%o leftover relation(s) still >=3 terms) -- handing off to t-space linear elimination\n", label, #stillHigher;
            return "STUCK", coeffOf, liveList, curFreeCount, kkCur, stillHigher, 0;
        end if;
        rows := [];
        relCs := [];
        for pr in newBinomial do
            Append(~rows, [pr[1][2][k] - pr[2][2][k] : k in [1..curFreeCount]]);
            Append(~relCs, -pr[2][1]/pr[1][1]);
        end for;
        oldVarExpr, newFree, kkCur, torsionDi := SNFRound(rows, relCs, curFreeCount, kkCur, label);
        if torsionDi ne 0 then
            return "TORSION", coeffOf, liveList, curFreeCount, kkCur, [], torsionDi;
        end if;
        ComposeCoeffOf(~coeffOf, liveList, oldVarExpr, curFreeCount, newFree, kkCur);
        curFreeCount := newFree;
        pending := stillHigher;
    end for;
    printf "  [%o] STUCK after 20 toric-solve rounds (%o leftover relation(s)) -- handing off to t-space linear elimination\n", label, #pending;
    return "STUCK", coeffOf, liveList, curFreeCount, kkCur, pending, 0;
end function;

/* generic: is g linear in one of the variables indexed by idxList (appears
   to exponent <=1 in every monomial, and to exponent exactly 1 in at least
   one)? Works on any polynomial over any ring with that many generators --
   used both on the STUCK escape hatch below. */
function FindLinearVar(g, idxList)
    mons := Monomials(g);
    for i0 in idxList do
        maxE := 0;
        for m in mons do
            e := Exponents(m)[i0];
            if e gt maxE then maxE := e; end if;
        end for;
        if maxE eq 1 then return true, i0; end if;
    end for;
    return false, 0;
end function;

function SplitLinear(g, i0, Rcp, nKp)
    mons := Monomials(g);
    coefs := Coefficients(g);
    A := Rcp!0; B := Rcp!0;
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        if e[i0] eq 1 then
            e2 := e; e2[i0] := 0;
            mon2 := Rcp!1;
            for z in [1..nKp] do
                if e2[z] gt 0 then mon2 *:= Rcp.z^e2[z]; end if;
            end for;
            A +:= coefs[idx]*mon2;
        else
            B +:= coefs[idx]*mons[idx];
        end if;
    end for;
    return A, B;
end function;

/* rewrite a polynomial over an m-variable ring that is known NOT to
   involve variable `dropIdx` into the (m-1)-variable ring RNew, via the
   index relabeling in `keepIdx` (keepIdx[pos] = original index of RNew.pos). */
function ReindexPolyDroppingVar(f, dropIdx, RNew, keepIdx)
    mons := Monomials(f);
    coefs := Coefficients(f);
    result := RNew!0;
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        newMon := RNew!1;
        for pos in [1..#keepIdx] do
            k := keepIdx[pos];
            if e[k] gt 0 then newMon *:= RNew.pos^e[k]; end if;
        end for;
        result +:= coefs[idx]*newMon;
    end for;
    return result;
end function;

/* lift a monomial <coeff,expVec> pair (possibly with NEGATIVE entries, as
   produced by SNFRound's unimodular transform) into an element of the
   rational function field Ft = Frac(R), R a poly ring with #expVec gens. */
function MakeFtElt(coeff, expVec, R, Ft)
    m := #expVec;
    posPart := R!1; negPart := R!1;
    for i in [1..m] do
        e := expVec[i];
        if e gt 0 then posPart *:= R.i^e;
        elif e lt 0 then negPart *:= R.i^(-e);
        end if;
    end for;
    return (Ft!coeff) * (Ft!posPart) / (Ft!negPart);
end function;

/* evaluate an ORIGINAL c[z]-space generator g as a single Ft element,
   given coeffOfFt : z -> Ft element for every live z. */
function EvalGenAsFt(g, coeffOfFt, nKp, Ft)
    mons := Monomials(g);
    coefs := Coefficients(g);
    acc := Ft!0;
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        term := Ft!coefs[idx];
        for z in [1..nKp] do
            if e[z] gt 0 and IsDefined(coeffOfFt, z) then
                term *:= coeffOfFt[z]^e[z];
            end if;
        end for;
        acc +:= term;
    end for;
    return acc;
end function;

/* ---------- Stage G: iterative t-space linear elimination ----------
   Takes SolveComponentFull's STUCK output (coeffOf/liveList/curFreeCount/
   kkCur/residualGens) and repeatedly looks for a leftover relation that is
   linear in some toric parameter t_i, eliminating it via a genuine
   rational-function substitution until either every leftover relation
   vanishes (SOLVED) or none is linear in any remaining t_i (STUCK, with a
   checkpoint saved).

   Returns: status ("SOLVED", "STUCK", or "INFEASIBLE"), coeffOfFt (z -> Ft
   element, Ft = Frac(kkCur[t_1..t_finalFree])), finalFreeCount, Ft, R (its
   polynomial ring), remaining residual Ft-elements (meaningful for STUCK
   and INFEASIBLE). Magma's `save` is a top-level-only statement, so on
   STUCK/INFEASIBLE this does NOT save a checkpoint itself -- the caller's
   top-level script must do that (see case5_Sep16.m for the pattern). */
function ResolveResidualViaLinearTi(coeffOf, liveList, curFreeCount, kkCur, residualGens, nKp, label)
    m := curFreeCount;
    R<[rr]> := PolynomialRing(kkCur, m);
    Ft := FieldOfFractions(R);

    coeffOfFt := AssociativeArray();
    for z in liveList do
        cz := coeffOf[z];
        coeffOfFt[z] := MakeFtElt(cz[1], cz[2], R, Ft);
    end for;

    curFt := Ft; curR := R; curM := m;
    curCoeffOfFt := coeffOfFt;
    curResiduals := [EvalGenAsFt(g, curCoeffOfFt, nKp, curFt) : g in residualGens];

    // Torus preimage of the component in the ORIGINAL t-coordinates.  The
    // parameters kept by each round are a subset of these, so every
    // elimination's coefficient A can be tested against it: if A vanishes on
    // the locus, the relation (= A*t_i + B, with B then vanishing too) puts no
    // condition on t_i there, and dividing by A would follow a wrong branch
    // (2026-09-27, st105_2211_1: gave a point with t_i = 0, off the torus).
    nums0 := [Numerator(e) : e in curResiduals | e ne 0];
    ILocus := #nums0 eq 0 select ideal<R | 0> else
              Saturation(ideal<R | nums0>, &*[R.i : i in [1..m]]);
    names := [1..m];     // names[k] = original index of the current k-th parameter

    round := 0;
    while true do
        round +:= 1;
        curResiduals := [e : e in curResiduals | e ne 0];
        if #curResiduals eq 0 then
            printf "  [%o] t-space elimination: all leftover relations vanished after %o round(s) -- SOLVED\n", label, round-1;
            return "SOLVED", curCoeffOfFt, curM, curFt, curR, [];
        end if;

        for e in curResiduals do
            numE := Numerator(e);
            if #Monomials(numE) eq 1 then
                printf "  [%o] t-space elimination: INFEASIBLE -- residual relation reduced to a single nonzero monomial term (%o), impossible since every t_i is a nonzero torus parameter.\n", label, numE;
                return "INFEASIBLE", curCoeffOfFt, curM, curFt, curR, curResiduals;
            end if;
        end for;

        foundVar := 0; foundRelIdx := 0; A := curR!0; B := curR!0; nSkipped := 0;
        back := hom< curR -> R | [R.names[k] : k in [1..curM]] >;
        for relIdx in [1..#curResiduals] do
            numE := Numerator(curResiduals[relIdx]);
            for i0 in [1..curM] do
                if Degree(numE, i0) ne 1 then continue; end if;
                A0, B0 := SplitLinear(numE, i0, curR, curM);
                if NormalForm(back(A0), ILocus) eq 0 then nSkipped +:= 1; continue; end if;
                foundVar := i0; foundRelIdx := relIdx; A := A0; B := B0;
                break;
            end for;
            if foundVar ne 0 then break; end if;
        end for;

        if foundVar eq 0 then
            printf "  [%o] t-space elimination: STUCK after %o round(s) -- no leftover relation is linear in any of the %o remaining toric parameter(s) with a coefficient that is nonzero on the component (%o skipped).\n", label, round-1, curM, nSkipped;
            return "STUCK", curCoeffOfFt, curM, curFt, curR, curResiduals;
        end if;
        if nSkipped gt 0 then
            printf "  [%o] t-space round %o: skipped %o linear choice(s) whose coefficient vanishes on the component\n", label, round, nSkipped;
        end if;

        printf "  [%o] t-space round %o: relation %o of %o is linear in t%o -- eliminating (%o toric parameter(s) remain after this).\n",
            label, round, foundRelIdx, #curResiduals, foundVar, curM-1;

        keepIdx := [k : k in [1..curM] | k ne foundVar];
        newM := curM - 1;
        RNew<[uu]> := PolynomialRing(kkCur, newM);
        FtNew := FieldOfFractions(RNew);

        ANew := ReindexPolyDroppingVar(A, foundVar, RNew, keepIdx);
        BNew := ReindexPolyDroppingVar(B, foundVar, RNew, keepIdx);
        tiVal := (FtNew!(-BNew)) / (FtNew!ANew);

        images := [];
        for k in [1..curM] do
            if k eq foundVar then
                Append(~images, tiVal);
            else
                pos := Index(keepIdx, k);
                Append(~images, FtNew!(RNew.pos));
            end if;
        end for;
        psi := hom< curFt -> FtNew | images >;

        newCoeffOfFt := AssociativeArray();
        for z in liveList do
            newCoeffOfFt[z] := psi(curCoeffOfFt[z]);
        end for;

        newResiduals := [];
        for relIdx2 in [1..#curResiduals] do
            if relIdx2 ne foundRelIdx then
                Append(~newResiduals, psi(curResiduals[relIdx2]));
            end if;
        end for;

        curFt := FtNew; curR := RNew; curM := newM;
        curCoeffOfFt := newCoeffOfFt;
        curResiduals := newResiduals;
        names := names[keepIdx];
    end while;
end function;

/* ---------- ProbablyRegular Hilbert-series check (cyclotomic-aware) ---------- */
function GradedPieceDimensionFromLMs(LMs, ambientDim, n)
    if n eq 0 then return 1; end if;
    count := 0;
    for w in CartesianPower([1..ambientDim], n) do
        ws := [w[i] : i in [1..n]];
        isStandard := true;
        for lm in LMs do
            l := #lm;
            if l gt n then continue; end if;
            for start in [1..(n-l+1)] do
                if ws[start..start+l-1] eq lm then isStandard := false; break; end if;
            end for;
            if not isStandard then break; end if;
        end for;
        if isStandard then count +:= 1; end if;
    end for;
    return count;
end function;

function HilbertSeriesCheck(F, rels, ambientDim)
    bound := 2*ambientDim;
    GB := GroebnerBasis(rels, bound);
    LMs := [ElementToSequence(LeadingMonomial(g)) : g in GB];
    for i in [0..2*ambientDim] do
        expected := Binomial(ambientDim + i - 1, ambientDim - 1);
        actual := GradedPieceDimensionFromLMs(LMs, ambientDim, i);
        if actual ne expected then
            return false, i, actual, expected;
        end if;
    end for;
    return true, -1, -1, -1;
end function;

function RandomNonzeroGF(GFp)
    repeat x := Random(GFp); until x ne 0;
    return x;
end function;

function FindRootOfUnity(n, GFp)
    if n eq 1 then return GFp!1; end if;
    p := #GFp;
    error if (p-1) mod n ne 0, "FindRootOfUnity: p-1 not divisible by n.";
    g := PrimitiveElement(GFp);
    return g^((p-1) div n);
end function;

/* zetaHom: false when zetaOrder=1 (plain Q(s)), else a hom BaseRing(kk)->GFp
   sending the cyclotomic generator to a genuine primitive zetaOrder-th
   root of unity in GFp. */
function EvalFFElt(x, s0, zetaHom, GFp)
    n := Numerator(x);
    d := Denominator(x);
    if zetaHom cmpeq false then
        nGF := Evaluate(ChangeRing(n, GFp), [s0]);
        dGF := Evaluate(ChangeRing(d, GFp), [s0]);
    else
        Rn := Parent(n);
        Rgfp := PolynomialRing(GFp, Rank(Rn));
        polyHom := hom<Rn -> Rgfp | zetaHom, [Rgfp.i : i in [1..Rank(Rn)]]>;
        nGF := Evaluate(polyHom(n), [s0]);
        dGF := Evaluate(polyHom(d), [s0]);
    end if;
    error if dGF eq 0, "EvalFFElt: s0 is a pole of this coefficient.";
    return nGF/dGF;
end function;

function EvalPolyNumeric(g, cVal, nKp, s0, zetaHom, GFp)
    result := GFp!0;
    mons := Monomials(g);
    coefs := Coefficients(g);
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        term := EvalFFElt(coefs[idx], s0, zetaHom, GFp);
        for z in [1..nKp] do
            if e[z] gt 0 then
                if IsDefined(cVal, z) then term *:= cVal[z]^e[z]; else term := GFp!0; end if;
            end if;
        end for;
        result +:= term;
    end for;
    return result;
end function;

function EvalMPolyNumeric(f, s0, zetaHom, GFp, tVals)
    result := GFp!0;
    mons := Monomials(f);
    coefs := Coefficients(f);
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        term := EvalFFElt(coefs[idx], s0, zetaHom, GFp);
        for i in [1..#tVals] do
            if e[i] gt 0 then term *:= tVals[i]^e[i]; end if;
        end for;
        result +:= term;
    end for;
    return result;
end function;

/* evaluate an element of Ft = Frac(kkCur[t_1..t_m]) numerically: specialize
   kkCur's own generator(s) via (s0, zetaHom) as usual, and the t_i's via
   tVals, by evaluating numerator and denominator (ordinary multivariate
   polys over kkCur) term by term with EvalFFElt/EvalPolyNumeric's style. */
function EvalFtEltNumeric(expr, s0, zetaHom, GFp, tVals)
    n := Numerator(expr);
    d := Denominator(expr);
    nGF := EvalMPolyNumeric(n, s0, zetaHom, GFp, tVals);
    dGF := EvalMPolyNumeric(d, s0, zetaHom, GFp, tVals);
    error if dGF eq 0, "EvalFtEltNumeric: chosen t-values are a pole of this coefficient.";
    return nGF/dGF;
end function;

/* ---------- "NoParam" variants (added 2026-09-17, for the rank-4 project):
   here kk is a PLAIN cyclotomic field -- mu is a single fixed tuple of
   roots of unity, not a 1-parameter family, so there is no transcendental
   generator "s" anywhere to specialize. Reduction to characteristic p is
   then just the direct ring hom kk -> GFp (zetaHom) applied to a kk
   constant -- no s0, no EvalFFElt Numerator/Denominator dance.

   Nothing else changes: SolveComponentFull, ResolveResidualViaLinearTi,
   and the whole toric/SNF lattice machinery only ever touch kk through
   generic field operations (+,*,/,^, kkCur!1), never assuming a
   transcendental generator, so they run identically over either kind of
   base field. Only this final numeric-verification layer differs. */
function EvalPolyNumericCyclo(g, cVal, nKp, zetaHom, GFp)
    result := GFp!0;
    mons := Monomials(g);
    coefs := Coefficients(g);
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        term := zetaHom(coefs[idx]);
        for z in [1..nKp] do
            if e[z] gt 0 then
                if IsDefined(cVal, z) then term *:= cVal[z]^e[z]; else term := GFp!0; end if;
            end if;
        end for;
        result +:= term;
    end for;
    return result;
end function;

function EvalMPolyNumericCyclo(f, zetaHom, GFp, tVals)
    result := GFp!0;
    mons := Monomials(f);
    coefs := Coefficients(f);
    for idx in [1..#mons] do
        e := Exponents(mons[idx]);
        term := zetaHom(coefs[idx]);
        for i in [1..#tVals] do
            if e[i] gt 0 then term *:= tVals[i]^e[i]; end if;
        end for;
        result +:= term;
    end for;
    return result;
end function;

function EvalFtEltNumericCyclo(expr, zetaHom, GFp, tVals)
    n := Numerator(expr);
    d := Denominator(expr);
    nGF := EvalMPolyNumericCyclo(n, zetaHom, GFp, tVals);
    dGF := EvalMPolyNumericCyclo(d, zetaHom, GFp, tVals);
    error if dGF eq 0, "EvalFtEltNumericCyclo: chosen t-values are a pole of this coefficient.";
    return nGF/dGF;
end function;

/* Returns a definitive verdict string:
     "REGULAR_CONFIRMED"  -- rank was >=6 at every tested point that reached
                             the Hilbert check, and it PASSED everywhere.
     "DEAD_HILBERT_FAIL"  -- rank was >=6 at some tested point, but the
                             Hilbert series didn't match there (a single
                             genuine FAIL is dispositive: if the family were
                             really flat and AS-regular, the Hilbert series
                             would be constant across it, so one confirmed
                             mismatch rules the whole component out).
     "DEAD_LOW_RANK"      -- (new, 2026-09-17, per user request) generic
                             rank was <=5 at EVERY tested point, so the
                             Hilbert check never even got to run anywhere.
                             Since the specialized 16x16 matrix must have
                             rank <=6 everywhere on the component (by the
                             Minors(GenericMatrix,7)=0 construction) and the
                             defining relations need rank EXACTLY 6 (a
                             10-dimensional quadratic relation space), rank
                             <=5 at multiple independent random points is
                             overwhelming evidence the GENERIC rank is <=5
                             on this whole component, not just an unlucky
                             specialization -- so it cannot support a
                             genuine AS-regular algebra. */
function RunProbablyRegular(coeffOf, liveList, curFreeCount, kkCur, nKp, RelTermsp, zOrder, label, testPrimes, deadSubs)
    anyValidRank := false;
    anyHilbertFail := false;
    for p in testPrimes do
        GFp := GF(p);
        if zOrder eq 1 then
            zetaHom := false;
        else
            zetaVal := FindRootOfUnity(zOrder, GFp);
            zetaHom := hom<BaseRing(kkCur) -> GFp | zetaVal>;
        end if;
        s0 := RandomNonzeroGF(GFp);
        tVals := [RandomNonzeroGF(GFp) : i in [1..curFreeCount]];
        cVal := AssociativeArray();
        for z in liveList do
            cz := coeffOf[z];
            v := EvalFFElt(cz[1], s0, zetaHom, GFp);
            for i in [1..curFreeCount] do
                if cz[2][i] ne 0 then v *:= tVals[i]^cz[2][i]; end if;
            end for;
            cVal[z] := v;
        end for;

        for sub in deadSubs do
            cVal[sub[1]] := EvalPolyNumeric(sub[2], cVal, nKp, s0, zetaHom, GFp);
        end for;

        cValFullVec := [ (IsDefined(cVal,z)) select cVal[z] else GFp!0 : z in [1..nKp] ];
        RelMatModP := [ Matrix(GFp, 16, 16, [ EvalFFElt(RelationMatrices[z][ii,jj], s0, zetaHom, GFp) : jj in [1..16], ii in [1..16] ]) : z in [1..nKp] ];
        MSpec := &+[ cValFullVec[z] * RelMatModP[z] : z in [1..nKp] ];
        directRank := Rank(MSpec);
        error if directRank gt 6, Sprintf("%o: IMPOSSIBLE generic rank %o > 6 at p=%o -- point is not actually on the component (bug upstream of the Hilbert check).", label, directRank, p);
        if directRank le 5 then
            printf "  point: p=%o, s=%o -- generic rank %o <= 5, fails the rank test -- skipping Hilbert check.\n", p, s0, directRank;
            continue;
        end if;

        F<x1,x2,x3,x4> := FreeAlgebra(GFp, 4);
        xs := [x1,x2,x3,x4];
        rels := [];
        for op in Keys(RelTermsp) do
            rhsPoly := F!0;
            for t in RelTermsp[op] do
                v := EvalPolyNumeric(t[2], cVal, nKp, s0, zetaHom, GFp);
                if v ne 0 then rhsPoly +:= v * xs[t[1][1]] * xs[t[1][2]]; end if;
            end for;
            if rhsPoly ne 0 then Append(~rels, rhsPoly); end if;
        end for;
        anyValidRank := true;
        printf "  point: p=%o, s=%o -- generic rank %o, %o relations, running bounded HilbertSeriesCheck...\n", p, s0, directRank, #rels;
        pass, faildeg, actual, expected := HilbertSeriesCheck(F, rels, 4);
        if pass then
            printf "    PASS -- matches commutative poly-ring Hilbert series through degree 8\n";
        else
            printf "    FAIL at degree %o: dim=%o expected=%o\n", faildeg, actual, expected;
            error if faildeg eq 2, Sprintf("%o: UNEXPECTED Hilbert-series FAIL at degree 2 (dim=%o expected=%o) despite generic rank exactly 6 at p=%o -- mathematically impossible for a rank-6 purely-quadratic relation space (16-6=10 always); investigate.", label, actual, expected, p);
            anyHilbertFail := true;
        end if;
    end for;
    if not anyValidRank then
        printf "  [%o] DEAD_LOW_RANK -- generic rank <=5 at all %o sampled point(s); the defining quadratic relation space has dimension >10 everywhere tested, so this component cannot support a genuine AS-regular algebra.\n", label, #testPrimes;
        return "DEAD_LOW_RANK";
    elif anyHilbertFail then
        return "DEAD_HILBERT_FAIL";
    else
        return "REGULAR_CONFIRMED";
    end if;
end function;

/* variant of RunProbablyRegular for a component solved via
   ResolveResidualViaLinearTi -- coeffOfFt maps z -> genuine Ft element
   (not the <coeff,expVec> monomial-pair format), so evaluation goes
   through EvalFtEltNumeric instead of a plain power-product loop. Same
   verdict strings as RunProbablyRegular -- see its header comment. */
function RunProbablyRegularFt(coeffOfFt, liveList, curFreeCount, kkCur, nKp, RelTermsp, zOrder, label, testPrimes, deadSubs)
    anyValidRank := false;
    anyHilbertFail := false;
    for p in testPrimes do
        GFp := GF(p);
        if zOrder eq 1 then
            zetaHom := false;
        else
            zetaVal := FindRootOfUnity(zOrder, GFp);
            zetaHom := hom<BaseRing(kkCur) -> GFp | zetaVal>;
        end if;
        s0 := RandomNonzeroGF(GFp);
        tVals := [RandomNonzeroGF(GFp) : i in [1..curFreeCount]];
        cVal := AssociativeArray();
        for z in liveList do
            cVal[z] := EvalFtEltNumeric(coeffOfFt[z], s0, zetaHom, GFp, tVals);
        end for;

        for sub in deadSubs do
            cVal[sub[1]] := EvalPolyNumeric(sub[2], cVal, nKp, s0, zetaHom, GFp);
        end for;

        cValFullVec := [ (IsDefined(cVal,z)) select cVal[z] else GFp!0 : z in [1..nKp] ];
        RelMatModP := [ Matrix(GFp, 16, 16, [ EvalFFElt(RelationMatrices[z][ii,jj], s0, zetaHom, GFp) : jj in [1..16], ii in [1..16] ]) : z in [1..nKp] ];
        MSpec := &+[ cValFullVec[z] * RelMatModP[z] : z in [1..nKp] ];
        directRank := Rank(MSpec);
        error if directRank gt 6, Sprintf("%o: IMPOSSIBLE generic rank %o > 6 at p=%o -- point is not actually on the component (bug upstream of the Hilbert check).", label, directRank, p);
        if directRank le 5 then
            printf "  point: p=%o, s=%o -- generic rank %o <= 5, fails the rank test -- skipping Hilbert check.\n", p, s0, directRank;
            continue;
        end if;

        F<x1,x2,x3,x4> := FreeAlgebra(GFp, 4);
        xs := [x1,x2,x3,x4];
        rels := [];
        for op in Keys(RelTermsp) do
            rhsPoly := F!0;
            for t in RelTermsp[op] do
                v := EvalPolyNumeric(t[2], cVal, nKp, s0, zetaHom, GFp);
                if v ne 0 then rhsPoly +:= v * xs[t[1][1]] * xs[t[1][2]]; end if;
            end for;
            if rhsPoly ne 0 then Append(~rels, rhsPoly); end if;
        end for;
        anyValidRank := true;
        printf "  point: p=%o, s=%o -- generic rank %o, %o relations, running bounded HilbertSeriesCheck...\n", p, s0, directRank, #rels;
        pass, faildeg, actual, expected := HilbertSeriesCheck(F, rels, 4);
        if pass then
            printf "    PASS -- matches commutative poly-ring Hilbert series through degree 8\n";
        else
            printf "    FAIL at degree %o: dim=%o expected=%o\n", faildeg, actual, expected;
            error if faildeg eq 2, Sprintf("%o: UNEXPECTED Hilbert-series FAIL at degree 2 (dim=%o expected=%o) despite generic rank exactly 6 at p=%o -- mathematically impossible for a rank-6 purely-quadratic relation space (16-6=10 always); investigate.", label, actual, expected, p);
            anyHilbertFail := true;
        end if;
    end for;
    if not anyValidRank then
        printf "  [%o] DEAD_LOW_RANK -- generic rank <=5 at all %o sampled point(s); the defining quadratic relation space has dimension >10 everywhere tested, so this component cannot support a genuine AS-regular algebra.\n", label, #testPrimes;
        return "DEAD_LOW_RANK";
    elif anyHilbertFail then
        return "DEAD_HILBERT_FAIL";
    else
        return "REGULAR_CONFIRMED";
    end if;
end function;

/* NoParam variant of RunProbablyRegular -- kk is a plain cyclotomic field
   (rank-4 project), coeffOf is still the <coeff,expVec> monomial-pair
   format (no toric parameters were eliminated via t-space elimination).
   Same verdict strings as RunProbablyRegular. */
function RunProbablyRegularNoParam(coeffOf, liveList, curFreeCount, kkCur, nKp, RelTermsp, zOrder, label, testPrimes, deadSubs)
    anyValidRank := false;
    anyHilbertFail := false;
    for p in testPrimes do
        GFp := GF(p);
        zetaVal := FindRootOfUnity(zOrder, GFp);
        zetaHom := hom<kkCur -> GFp | zetaVal>;
        tVals := [RandomNonzeroGF(GFp) : i in [1..curFreeCount]];
        cVal := AssociativeArray();
        for z in liveList do
            cz := coeffOf[z];
            v := zetaHom(cz[1]);
            for i in [1..curFreeCount] do
                if cz[2][i] ne 0 then v *:= tVals[i]^cz[2][i]; end if;
            end for;
            cVal[z] := v;
        end for;

        for sub in deadSubs do
            cVal[sub[1]] := EvalPolyNumericCyclo(sub[2], cVal, nKp, zetaHom, GFp);
        end for;

        cValFullVec := [ (IsDefined(cVal,z)) select cVal[z] else GFp!0 : z in [1..nKp] ];
        RelMatModP := [ Matrix(GFp, 16, 16, [ zetaHom(RelationMatrices[z][ii,jj]) : jj in [1..16], ii in [1..16] ]) : z in [1..nKp] ];
        MSpec := &+[ cValFullVec[z] * RelMatModP[z] : z in [1..nKp] ];
        directRank := Rank(MSpec);
        error if directRank gt 6, Sprintf("%o: IMPOSSIBLE generic rank %o > 6 at p=%o -- point is not actually on the component (bug upstream of the Hilbert check).", label, directRank, p);
        if directRank le 5 then
            printf "  point: p=%o -- generic rank %o <= 5, fails the rank test -- skipping Hilbert check.\n", p, directRank;
            continue;
        end if;

        F<x1,x2,x3,x4> := FreeAlgebra(GFp, 4);
        xs := [x1,x2,x3,x4];
        rels := [];
        for op in Keys(RelTermsp) do
            rhsPoly := F!0;
            for t in RelTermsp[op] do
                v := EvalPolyNumericCyclo(t[2], cVal, nKp, zetaHom, GFp);
                if v ne 0 then rhsPoly +:= v * xs[t[1][1]] * xs[t[1][2]]; end if;
            end for;
            if rhsPoly ne 0 then Append(~rels, rhsPoly); end if;
        end for;
        anyValidRank := true;
        printf "  point: p=%o -- generic rank %o, %o relations, running bounded HilbertSeriesCheck...\n", p, directRank, #rels;
        pass, faildeg, actual, expected := HilbertSeriesCheck(F, rels, 4);
        if pass then
            printf "    PASS -- matches commutative poly-ring Hilbert series through degree 8\n";
        else
            printf "    FAIL at degree %o: dim=%o expected=%o\n", faildeg, actual, expected;
            error if faildeg eq 2, Sprintf("%o: UNEXPECTED Hilbert-series FAIL at degree 2 (dim=%o expected=%o) despite generic rank exactly 6 at p=%o -- mathematically impossible for a rank-6 purely-quadratic relation space (16-6=10 always); investigate.", label, actual, expected, p);
            anyHilbertFail := true;
        end if;
    end for;
    if not anyValidRank then
        printf "  [%o] DEAD_LOW_RANK -- generic rank <=5 at all %o sampled point(s); the defining quadratic relation space has dimension >10 everywhere tested, so this component cannot support a genuine AS-regular algebra.\n", label, #testPrimes;
        return "DEAD_LOW_RANK";
    elif anyHilbertFail then
        return "DEAD_HILBERT_FAIL";
    else
        return "REGULAR_CONFIRMED";
    end if;
end function;

/* NoParam variant of RunProbablyRegularFt -- for a component solved via
   ResolveResidualViaLinearTi under a plain-cyclotomic kk. coeffOfFt maps
   z -> genuine Ft element; evaluation goes through
   EvalFtEltNumericCyclo/EvalMPolyNumericCyclo instead of the s0-based
   ones. Same verdict strings. */
function RunProbablyRegularFtNoParam(coeffOfFt, liveList, curFreeCount, kkCur, nKp, RelTermsp, zOrder, label, testPrimes, deadSubs)
    anyValidRank := false;
    anyHilbertFail := false;
    for p in testPrimes do
        GFp := GF(p);
        zetaVal := FindRootOfUnity(zOrder, GFp);
        zetaHom := hom<kkCur -> GFp | zetaVal>;
        tVals := [RandomNonzeroGF(GFp) : i in [1..curFreeCount]];
        cVal := AssociativeArray();
        for z in liveList do
            cVal[z] := EvalFtEltNumericCyclo(coeffOfFt[z], zetaHom, GFp, tVals);
        end for;

        for sub in deadSubs do
            cVal[sub[1]] := EvalPolyNumericCyclo(sub[2], cVal, nKp, zetaHom, GFp);
        end for;

        cValFullVec := [ (IsDefined(cVal,z)) select cVal[z] else GFp!0 : z in [1..nKp] ];
        RelMatModP := [ Matrix(GFp, 16, 16, [ zetaHom(RelationMatrices[z][ii,jj]) : jj in [1..16], ii in [1..16] ]) : z in [1..nKp] ];
        MSpec := &+[ cValFullVec[z] * RelMatModP[z] : z in [1..nKp] ];
        directRank := Rank(MSpec);
        error if directRank gt 6, Sprintf("%o: IMPOSSIBLE generic rank %o > 6 at p=%o -- point is not actually on the component (bug upstream of the Hilbert check).", label, directRank, p);
        if directRank le 5 then
            printf "  point: p=%o -- generic rank %o <= 5, fails the rank test -- skipping Hilbert check.\n", p, directRank;
            continue;
        end if;

        F<x1,x2,x3,x4> := FreeAlgebra(GFp, 4);
        xs := [x1,x2,x3,x4];
        rels := [];
        for op in Keys(RelTermsp) do
            rhsPoly := F!0;
            for t in RelTermsp[op] do
                v := EvalPolyNumericCyclo(t[2], cVal, nKp, zetaHom, GFp);
                if v ne 0 then rhsPoly +:= v * xs[t[1][1]] * xs[t[1][2]]; end if;
            end for;
            if rhsPoly ne 0 then Append(~rels, rhsPoly); end if;
        end for;
        anyValidRank := true;
        printf "  point: p=%o -- generic rank %o, %o relations, running bounded HilbertSeriesCheck...\n", p, directRank, #rels;
        pass, faildeg, actual, expected := HilbertSeriesCheck(F, rels, 4);
        if pass then
            printf "    PASS -- matches commutative poly-ring Hilbert series through degree 8\n";
        else
            printf "    FAIL at degree %o: dim=%o expected=%o\n", faildeg, actual, expected;
            error if faildeg eq 2, Sprintf("%o: UNEXPECTED Hilbert-series FAIL at degree 2 (dim=%o expected=%o) despite generic rank exactly 6 at p=%o -- mathematically impossible for a rank-6 purely-quadratic relation space (16-6=10 always); investigate.", label, actual, expected, p);
            anyHilbertFail := true;
        end if;
    end for;
    if not anyValidRank then
        printf "  [%o] DEAD_LOW_RANK -- generic rank <=5 at all %o sampled point(s); the defining quadratic relation space has dimension >10 everywhere tested, so this component cannot support a genuine AS-regular algebra.\n", label, #testPrimes;
        return "DEAD_LOW_RANK";
    elif anyHilbertFail then
        return "DEAD_HILBERT_FAIL";
    else
        return "REGULAR_CONFIRMED";
    end if;
end function;

/* ================================================================
   Exact generic-point verification (added 2026-09-23).

   The RunProbablyRegular* functions above evaluate the component at ONE
   random point mod p per test prime. dim A_d is upper semicontinuous
   (it is 4^d minus the rank of a matrix whose entries are polynomial in
   the c's, and rank is lower semicontinuous), so a special point can only
   have LARGER graded pieces / SMALLER relation rank than the generic
   point. A too-large FAIL or rank<=5 at an unlucky point therefore does
   not by itself prove anything about the generic point.

   Here nothing is specialized: the toric/t-space solve already gives a
   rational parametrization c[z] = element of Ft = kk(t_1..t_m), so we
   run the same rank test and bounded noncommutative Groebner basis over
   Ft itself. Ft is a rational function field, so lowest terms is plain
   polynomial gcd (Magma normalizes automatically).

   For that to be the generic point of the variety we must know the
   parametrization is dominant. CheckGenericPointDominant certifies this
   against W = comp + <c[z] - sub : Stage E substitutions>: every
   generator of W vanishes at the Ft-point, and the Jacobian of the
   parametrization has rank = dim W, so the image closure is a
   top-dimensional component of W; rad(W) is also decomposed so a
   reducible W (other components not covered) gets flagged.

   Verdicts (ExactGenericVerdict):
     "DEAD_LOW_RANK"      generic 16x16 rank <= 5, hence <= 5 everywhere.
     "DEAD_HILBERT_FAIL"  generic dim A_d > expected for some d <= 8,
                          hence > expected at every point.
     "REGULAR_CONFIRMED"  generic dims equal the polynomial-ring dims
                          through degree 8.
     "GENERIC_TOO_SMALL"  some generic dim A_d < expected and none too
                          large -- special points might still jump up to
                          the right series; needs a closer look.
   ================================================================ */

/* Ft and z -> Ft element, from SolveComponentFull's <coeff, expVec> pairs */
function GenericPointFromPairs(coeffOf, liveList, curFreeCount, kkCur)
    coeffOfFt := AssociativeArray();
    if curFreeCount eq 0 then
        for z in liveList do coeffOfFt[z] := kkCur!(coeffOf[z][1]); end for;
        return kkCur, coeffOfFt;
    end if;
    R<[tt]> := PolynomialRing(kkCur, curFreeCount);
    Ft := FieldOfFractions(R);
    for z in liveList do
        coeffOfFt[z] := MakeFtElt(coeffOf[z][1], coeffOf[z][2], R, Ft);
    end for;
    return Ft, coeffOfFt;
end function;

/* full c-vector over Ft: live variables from the parametrization, Stage E
   substitutions applied in order (same order and zero-default as
   EvalPolyNumeric does numerically), everything else 0 */
function GenericCVector(coeffOfFt, liveList, Ft, nKp, deadSubs)
    cVec := [Ft!0 : z in [1..nKp]];
    for z in liveList do cVec[z] := Ft!coeffOfFt[z]; end for;
    for sub in deadSubs do cVec[sub[1]] := Evaluate(sub[2], cVec); end for;
    return cVec;
end function;

function CheckGenericPointDominant(cVec, Ft, freeCount, compGens, deadSubs, Rcp, nKp, label)
    Wgens := compGens cat [Rcp.(sub[1]) - sub[2] : sub in deadSubs];
    for g in Wgens do
        if Evaluate(g, cVec) ne 0 then
            printf "  [%o] exact check: generic point does NOT satisfy W (generator %o) -- parametrization bug.\n", label, g;
            return false, "NOT_ON_VARIETY";
        end if;
    end for;
    W := ideal<Rcp | Wgens>;
    dimW := Dimension(W);
    if freeCount eq 0 then
        jacRank := 0;
    else
        J := Matrix(Ft, nKp, freeCount, [Derivative(cVec[z], i) : i in [1..freeCount], z in [1..nKp]]);
        jacRank := Rank(J);
    end if;
    pcW := PrimaryDecomposition(Radical(W));
    printf "  [%o] exact check: parametrization by %o parameter(s), Jacobian rank %o, dim W = %o, rad(W) has %o component(s)\n",
        label, freeCount, jacRank, dimW, #pcW;
    if jacRank ne dimW then
        return false, "NOT_DOMINANT";
    end if;
    if #pcW gt 1 then
        return false, "W_REDUCIBLE";
    end if;
    return true, "OK";
end function;

function ExactGenericVerdict(cVec, Ft, RelMatp, RelTermsp, nKp, label)
    M := &+[cVec[z] * Matrix(Ft, 16, 16, [Ft!e : e in Eltseq(RelMatp[z])]) : z in [1..nKp]];
    genRank := Rank(M);
    error if genRank gt 6, Sprintf("%o: IMPOSSIBLE generic rank %o > 6 over the function field -- generic point is not on the component.", label, genRank);
    if genRank le 5 then
        printf "  [%o] exact check: generic rank %o <= 5 over the function field -- DEAD_LOW_RANK (proven)\n", label, genRank;
        return "DEAD_LOW_RANK";
    end if;

    F<x1,x2,x3,x4> := FreeAlgebra(Ft, 4);
    xs := [x1,x2,x3,x4];
    rels := [];
    for op in Keys(RelTermsp) do
        rhsPoly := F!0;
        for t in RelTermsp[op] do
            v := Evaluate(t[2], cVec);
            if v ne 0 then rhsPoly +:= v * xs[t[1][1]] * xs[t[1][2]]; end if;
        end for;
        if rhsPoly ne 0 then Append(~rels, rhsPoly); end if;
    end for;
    printf "  [%o] exact check: generic rank 6, %o relations over the function field, bounded GB degree by degree...\n", label, #rels;

    /* raise the GB bound one degree at a time and stop at the first
       too-large piece -- that is already a proof, and the high-degree GBs
       over Ft are the expensive part */
    tooSmall := [];
    for d in [3..8] do
        t0 := Cputime();
        GB := GroebnerBasis(rels, d);
        LMs := [ElementToSequence(LeadingMonomial(g)) : g in GB];
        actual := GradedPieceDimensionFromLMs(LMs, 4, d);
        expected := Binomial(d + 3, 3);
        printf "    degree %o: generic dim %o, expected %o (%.1os)\n", d, actual, expected, Cputime(t0);
        if actual gt expected then
            printf "  [%o] exact check: generic dim A_%o = %o > %o -- DEAD_HILBERT_FAIL (proven)\n", label, d, actual, expected;
            return "DEAD_HILBERT_FAIL";
        elif actual lt expected then
            Append(~tooSmall, d);
        end if;
    end for;
    if #tooSmall gt 0 then
        printf "  [%o] exact check: generic dims TOO SMALL in degree(s) %o, never too large through 8 -- GENERIC_TOO_SMALL\n", label, tooSmall;
        return "GENERIC_TOO_SMALL";
    end if;
    printf "  [%o] exact check: generic Hilbert series matches through degree 8 -- REGULAR_CONFIRMED\n", label;
    return "REGULAR_CONFIRMED";
end function;

/* one-call wrapper for the per-component loop. isPairs: coeffData is
   SolveComponentFull's coeffOf (pairs); otherwise it is
   ResolveResidualViaLinearTi's coeffOfFt, with FtIn its field. */
function RunExactGeneric(coeffData, isPairs, FtIn, liveList, freeCount, kkCur, compGens, deadSubs, Rcp, RelMatp, RelTermsp, nKp, label)
    if isPairs then
        Ft, coeffOfFt := GenericPointFromPairs(coeffData, liveList, freeCount, kkCur);
    else
        Ft := FtIn; coeffOfFt := coeffData;
    end if;
    cVec := GenericCVector(coeffOfFt, liveList, Ft, nKp, deadSubs);
    okDom, domStatus := CheckGenericPointDominant(cVec, Ft, freeCount, compGens, deadSubs, Rcp, nKp, label);
    verdict := ExactGenericVerdict(cVec, Ft, RelMatp, RelTermsp, nKp, label);
    if not okDom then
        return verdict cat "_UNCERTIFIED(" cat domStatus cat ")";
    end if;
    return verdict;
end function;
