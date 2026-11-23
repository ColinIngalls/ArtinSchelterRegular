// ---- stage QCN tail (appended after stageQC_tail.m without its quit;): Nakayama automorphism at the point p from the
// twisted superpotential (nakayama_lib.m), for a candidate that is mu-symmetric in the pipeline coordinates.
// Prints whether it is diagonal and how it compares with the skew polynomial ring x_i x_j + mu_ij x_j x_i
// (free pairs: mu = 1).
load "../nakayama_lib.m";  // run from stageK/
if qcverdict ne "QC_SKIP" and assigned RpQ then
    okN, SN := Nakayama(RpQ);
    if not okN then
        printf "QCNAK %o FAILED %o\n", label, SN;
    else
        muf := func< i, j | IsDefined(mu, <i, j>) select mu[<i, j>] else KQ!1 >;
        prs := [ <i, j> : i in [1..D], j in [1..D] | i lt j ];
        R0 := Matrix(KQ, #prs, D^2, [ [ (t eq w2(pr[1], pr[2])) select KQ!1 else ((t eq w2(pr[2], pr[1])) select muf(pr[1], pr[2]) else KQ!0) : t in [1..D^2] ] : pr in prs ]);
        ok0, S0 := Nakayama(R0);
        printf "QCNAK %o diagonal=%o diag=%o skewpoly_diag=%o ratio=%o\n", label, IsDiagonal(SN),
            IsDiagonal(SN) select Diagonal(SN) else [], ok0 select Diagonal(S0) else [],
            (IsDiagonal(SN) and ok0) select [ SN[i, i] / S0[i, i] : i in [1..D] ] else [];
    end if;
end if;
quit;
