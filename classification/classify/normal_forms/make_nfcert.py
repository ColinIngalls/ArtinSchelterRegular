"""make_nfcert.py [MAXREL=../../paper_data/maximal_relations.txt] (2026-11-28): EXACT certificates of the normal forms of
Appendix B.  For each family F in nf_spec.json writes cert/F.m (Magma; run from this directory: cert/run_all.sh).

Input: the generic relations A(p) of F (generic_relations.txt = the stage-C generic point, itself checked exactly
against the certified generic relation matrix Mg: EXACTCHECK lines of ../../paper_data/check_appendix_relations_exact.out
of 2026-11-22) and the PRINTED normal form NF of F (the six relations in MAXREL, parsed from the text).

Over the function field F_p of the free parameters p (after the reparametrisation 'subst' used to make the eigenvalues
of N_a rational, e.g. p4 = L^2 p6; it is dominant onto the parameter space), the job
  1. puts A(p) in canonical form: kind gl2 -- eigenbasis of the canonical endomorphism N_a of the 2-dim eta-eigenspace
     (both orders of the eigenvalues are tried), then the torus normalisation 'Sn' (three coefficients = 1, weights of
     index 1); kind torus -- torus normalisation only.  Every coefficient of the canonical form is a torus invariant;
  2. computes the coordinates X(p) in F_p ('defs': stratum parameters, the eigenvalue evF[1], invariants Iv(row, col));
  3. puts NF(X(p)) in canonical form the same way and checks that ALL invariants agree identically in F_p.
     Then g(p) . A(p) = NF(X(p)) for an explicit g(p) in GL_4 (eigenvector matrix, torus element):  NF lies on the family;
  4. checks that the Jacobian of X(p) with respect to p has rank #coordinates = family dimension (at a random rational
     point -- the maximum over up to 10 points; rank at a point <= generic rank), so X is dominant and NF is generic;
  5. checks each printed line "s_j = <expr>" identically (eta in the coordinates).
Output line:  NFCERT <F> OK invariants <n> jacobian <r>/<#coords> eta <true|none>   (or BAD ...).
"""
import json, re, sys, os
here = os.path.dirname(os.path.abspath(__file__))
MAXREL = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', '..', 'paper_data', 'maximal_relations.txt')
spec = json.load(open(os.path.join(here, 'nf_spec.json')))
def read_rel(path):
    fams, cur = {}, None
    for line in open(path):
        if re.match(r'F\d+ ', line):
            cur = line.split()[0]; fams[cur] = dict(hdr=line.strip(), notes=[], rels=[])
        elif line.startswith('  # ') and cur: fams[cur]['notes'].append(line[4:].strip())
        elif line.startswith('  ') and cur: fams[cur]['rels'].append(line.strip())
    return fams
old, new = read_rel(os.path.join(here, 'generic_relations.txt')), read_rel(MAXREL)
def ymon(s):
    s = re.sub(r'x(\d)\^2', lambda m: 'y%s%s' % (m.group(1), m.group(1)), s)
    s = re.sub(r'x(\d)\*x(\d)', lambda m: 'y%s%s' % (m.group(1), m.group(2)), s)
    assert 'x' not in s, s
    return s
os.makedirs(os.path.join(here, 'cert'), exist_ok=True)
for lab, sp in spec.items():
    assert any(n.startswith('normal form') for n in new[lab]['notes']), '%s: MAXREL has no normal form' % lab
    co = sp['coords']
    m = sp['field'] + '\nidx := func< i, j | 4*(i-1) + j >;\npair := %s;\nload "nf_lib.m";\n' % sp['pair']
    m += 'F := RationalFunctionField(K, %d); AssignNames(~F, %s);\n' % (len(sp['free']), json.dumps(sp['free']))
    m += ''.join('%s := F.%d; ' % (v, i + 1) for i, v in enumerate(sp['free'])) + '\n'
    for k, ex in sp['subst'].items():
        if k != 's1': m += '%s := F!(%s);\n' % (k, ex)
    if 's1' in sp['subst']: m += 's1 := F!(%s);\n' % sp['subst']['s1']
    m += 'z := F!z;\n'
    if 'pr := ' in sp['field']: m += 'r := F!r;\n'
    m += 'YS := PolynomialRing(F, 16);\n' + ' '.join('y%d%d := YS.%d;' % (i, j, 4 * (i - 1) + j) for i in range(1, 5) for j in range(1, 5)) + '\n'
    m += 'RR := [ YS | ' + ',\n  '.join(ymon(r) for r in old[lab]['rels']) + ' ];\n'
    m += 'M0 := EchelonForm(Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in RR ]));\n'
    m += 'assert Rank(M0) eq 6;\nSn := %s;\n' % sp['Sn']
    if sp['kind'] == 'gl2':
        m += '''function Canon(M, ev)
  ok, Nm := NmatOf(EchelonForm(M), %d, pair);
  if not ok then return false, _, _; end if;
  Mg := EigenTransform(EchelonForm(M), pair, Nm, ev);
  S := Support(Mg);
  return true, S, TorusInvariants(Mg, S, Sn);
end function;
function Evs(M)
  ok, Nm := NmatOf(EchelonForm(M), %d, pair);
  if not ok then return []; end if;
  r := [ x[1] : x in Roots(CharacteristicPolynomial(Nm)) ];
  return #r eq 2 select [ r, Reverse(r) ] else [];
end function;
''' % (sp['a'], sp['a'])
    else:
        m += '''function Canon(M, ev)
  Mg := EchelonForm(M); S := Support(Mg);
  return true, S, TorusInvariants(Mg, S, Sn);
end function;
function Evs(M) return [ [] ]; end function;
'''
    m += 'function NFmat(X)\n' + ''.join('  %s := X[%d];\n' % (c, i + 1) for i, c in enumerate(co))
    m += '  NR := [ YS | ' + ',\n    '.join(ymon(r) for r in new[lab]['rels']) + ' ];\n'
    m += '  return Matrix(F, 6, 16, [ [ MonomialCoefficient(rr, YS.k) : k in [1..16] ] : rr in NR ]);\nend function;\n'
    seta = {k: v for k, v in sp['s_expr'].items() if v}
    m += 'function EtaOK(X)\n' + ''.join('  C_%s := X[%d];\n' % (c, i + 1) for i, c in enumerate(co))
    m += '  return [ %s ];\nend function;\n' % ', '.join('F!%s eq F!(%s)' % (k, v) for k, v in sorted(seta.items())) if seta else '  return [ true ];\nend function;\n'
    m += '''done := false;
for evF in Evs(M0) do
  good := true;
  try
    okF, S, INV := Canon(M0, evF);
    Iv := func< r, c | INV[Index(S, <r, c>)] >;
    X := [ F | %s ];
    NM := NFmat(X);
  catch e
    good := false;
  end try;
  if not good or Rank(NM) ne 6 then continue; end if;
  for ev2 in Evs(NM) do
    try
      ok3, S2, INV2 := Canon(NM, ev2);
    catch e
      ok3 := false;
    end try;
    if ok3 and Seqset(S2) eq Seqset(S) and forall{ k : k in [1..#S] | INV2[Index(S2, S[k])] eq INV[k] } then
      nv := Rank(F);
      Dq := func< f, i | (Derivative(Numerator(f), i)*Denominator(f) - Numerator(f)*Derivative(Denominator(f), i)) / Denominator(f)^2 >;
      rk := 0;
      if #X gt 0 then
        J := [ [ Dq(x, i) : i in [1..nv] ] : x in X ];
        for tries in [1..10] do
          pt := [ K!Random([-30..30])/Random([1..30]) : i in [1..nv] ];
          try
            Jp := Matrix(K, #X, nv, [ Evaluate(Numerator(J[r][i]), pt)/Evaluate(Denominator(J[r][i]), pt) : i in [1..nv], r in [1..#X] ]);
            rk := Max(rk, Rank(Jp)); if rk eq #X then break; end if;
          catch e ; end try;
        end for;
      end if;
      et := EtaOK(X);
      printf "NFCERT %s %%o invariants %%o jacobian %%o/%%o eta %%o\\n", (rk eq #X and forall{ e : e in et | e }) select "OK" else "BAD", #S, rk, #X, %s;
      printf "coordinates X(p) = %%o\\n", X;
      done := true; break evF;
    end if;
  end for;
end for;
if not done then printf "NFCERT %s BAD no match\\n"; end if;
quit;
''' % (', '.join(sp['defs']), lab, '"none"' if not seta else 'et', lab)
    open(os.path.join(here, 'cert', lab + '.m'), 'w').write(m)
with open(os.path.join(here, 'cert', 'run_all.sh'), 'w') as fh:
    fh.write('#!/bin/bash\n# run from classify/normal_forms (Magma): all normal-form certificates -> nfcert.out\ncd "$(dirname "$0")/.."\n'
             'ls cert/F*.m | xargs -P 8 -I{} sh -c "magma -b {} < /dev/null > {}.log 2>&1"\n'
             'grep -h "^NFCERT" cert/F*.m.log | sort -V > nfcert.out; cat nfcert.out\n')
print(len(spec), 'certificate jobs written to', os.path.join(here, 'cert'))
