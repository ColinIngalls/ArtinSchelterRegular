"""torus_check.py: for F45/47/49/51, every coefficient of the generic point is (constant) * (Laurent monomial in p1..p4).
The diagonal torus x_a -> l_a x_a multiplies the coefficient of x_a x_b in a relation with leading word x_c x_d by
l_a l_b / (l_c l_d).  The family is ONE torus orbit (on the open set p != 0) iff every rational linear relation among
the torus characters chi_t also holds among the p-exponents e_t (then for any p, p' some l over C-bar moves p to p').
Prints the check and the ranks."""
import re
from fractions import Fraction
def rank(M):
    M = [[Fraction(x) for x in r] for r in M]; r = 0
    for c in range(len(M[0]) if M else 0):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]; M[i] = [x - f*y for x, y in zip(M[i], M[r])]
        r += 1
    return r
from make_input import FAM, rels, terms
for F in FAM:
    chis, es = [], []
    for rel in rels[F][-6:]:
        ts = terms(rel); a0, b0, _ = ts[0]
        for a, b, c in ts[1:]:
            chi = [0]*4; chi[a-1] += 1; chi[b-1] += 1; chi[a0-1] -= 1; chi[b0-1] -= 1
            e = [0]*4
            for k in range(1, 5):
                for m in re.finditer(r'(/?)\*?p%d\b' % k, c):
                    e[k-1] += -1 if m.group(1) == '/' else 1
            chis.append(chi); es.append(e)
    rX, rE, rXE = rank(chis), rank(es), rank([c + e for c, e in zip(chis, es)])
    ok = rXE == rX                              # left kernel of chi contained in left kernel of e
    print(F, 'terms', len(chis), 'rank chi', rX, 'rank e', rE, 'rank [chi|e]', rXE,
          'ONE_TORUS_ORBIT' if ok else 'NOT')
