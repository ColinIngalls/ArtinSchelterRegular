"""make_relcheck_exact.py (2026-11-22, v27 review item 2): EXACT check of the printed relations of Appendix B.

For each maximal family F<n>, writes relcheck/F<n>.m = relname/F<n>.m (the stage-C/RC/K job up to the certified generic
relation matrix Mg over its field Ft, + relname_tail.m which names the generators) without its final `quit;`, followed by
a tail that
  * binds the printed symbols to the field generators: p_k -> k-th free parameter of Ft, s_j / u_j -> branch coordinate
    (or its root), r, a -> the adjoined number-field generators, z -> the root of unity of the job's cyclotomic field;
  * evaluates the six printed relations of paper_data/maximal_relations.txt (the text of Appendix B) in the free algebra
    over Ft, and forms their 6 x 16 coefficient matrix Mp;
  * prints EXACTCHECK <label> rankP <rank Mp> rankG <rank Mg> rankJ <rank [Mp ; Mg]> -> OK iff 6, 6, 6,
    i.e. the printed relations are linearly independent over Ft and span exactly the certified generic relation space.
All arithmetic is over the exact function field Ft (no specialisation).  Run on m2box from ~/scratch/classify:
    python3 make_relcheck_exact.py maximal_relations.txt ;  then relcheck/run_all.sh
Families printed in normal form (note line "normal form, ...") are skipped: their printed relations are isomorphic to,
not equal to, the generic point; they are certified by normal_forms/make_nfcert.py (NFCERT lines).
"""
import re, sys, os, glob
# relname/F<n>.m carry the labels of the run that made them (11-21; F1..F92 before the F83 = F84 merge of 11-28): find
# the job of a family by its StratumId / Combo / CompId line, not by its label.
RELNAME = {}
for fn in glob.glob('relname/F*.m'):
    m = re.search(r'StratumId := (\d+); Combo := "(\d+)"; CompId := "?(\w+)"?;', open(fn).read(4000))
    if m: RELNAME['st%03d_%s_%s' % (int(m.group(1)), m.group(2), m.group(3))] = fn
src = sys.argv[1] if len(sys.argv) > 1 else '../paper_data/maximal_relations.txt'
os.makedirs('relcheck', exist_ok=True)
fams, cur = [], None
for line in open(src):
    if re.match(r'F\d+ ', line):
        cur = dict(label=line.split()[0], name=line.split()[1], rels=[]); fams.append(cur)
    elif line.startswith('  # normal form'): cur['nf'] = True        # certified by normal_forms/make_nfcert.py instead
    elif line.startswith('  # ') or not line.strip(): continue
    elif line.startswith('  ') and cur: cur['rels'].append(line.strip())

TAIL = r'''
// ---- exact check of the printed relations (make_relcheck_exact.py) ----
NG := [];  BB := B0;
if Type(BB) eq FldFunRat then BB := BaseRing(BB); end if;
while Type(BB) eq FldNum do Append(~NG, BB.1); BB := BaseField(BB); end while;
function BrC(j, nf, FF, BF)
    if nf gt 0 then return FF.j; end if;
    return FF!(BF.j);
end function;
z := Ft!(K.1);
x1 := FA.1; x2 := FA.2; x3 := FA.3; x4 := FA.4;
%(binds)s
PR := [ FA | %(rels)s ];
Mp := Matrix(Ft, #PR, D^2, &cat[ [ MonomialCoefficient(PR[i], xs[(j-1) div D + 1] * xs[(j-1) mod D + 1]) : j in [1..D^2] ] : i in [1..#PR] ]);
rP := Rank(Mp); rG := Rank(Mg); rJ := Rank(VerticalJoin(Mp, Mg));
printf "EXACTCHECK %%o rankP %%o rankG %%o rankJ %%o %%o\n", label, rP, rG, rJ, (rP eq 6 and rG eq 6 and rJ eq 6) select "OK" else "BAD";
quit;
'''
nf = [f['label'] for f in fams if f.get('nf')]
fams = [f for f in fams if not f.get('nf')]
print(len(nf), 'normal-form families skipped (normal_forms/cert):', ' '.join(nf))
for f in fams:
    text = ' '.join(f['rels'])
    syms = sorted(set(re.findall(r'\b(?!x[1-4]\b)[a-z]\w*', text)) - {'z'})
    binds = []
    for s in syms:
        m = re.fullmatch(r'p(\d+)', s)
        if m: binds.append('%s := Ft.(nfirst + %s);' % (s, m.group(1))); continue
        m = re.fullmatch(r'[su](\d+)', s)
        if m: binds.append('%s := BrC(%s, nfirst, Ft, B0);' % (s, m.group(1))); continue
        if s in ('r', 'a', 'b', 'c'): binds.append('%s := Ft!NG[%d];' % (s, 'rabc'.index(s) + 1)); continue
        raise SystemExit('unknown symbol %s in %s' % (s, f['label']))
    rels = ',\n    '.join(f['rels'])
    body = open(RELNAME[f['name']]).read().rstrip()
    assert body.endswith('quit;'), f['label']
    body = body[:-5]
    with open('relcheck/%s.m' % f['label'], 'w') as fh:
        fh.write(body + TAIL % dict(binds='\n'.join(binds), rels=rels))
open('relcheck/labels.txt', 'w').write(''.join('%s %s\n' % (f['label'], f['name']) for f in fams))
print(len(fams), 'jobs written')
