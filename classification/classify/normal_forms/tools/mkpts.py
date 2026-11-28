# python3 mkpts.py F87 40 -> pts/F87_pts.m : Magma list PTS of 6x16 matrices over K (exact random points), + params
import re, sys, subprocess, random
lab, n = sys.argv[1], int(sys.argv[2])
usq = len(sys.argv) > 3 and sys.argv[3] == 'usq'
cons = [a[6:] for a in sys.argv if a.startswith('--set=')]
tag = ([a[6:] for a in sys.argv if a.startswith('--tag=')] or [''])[0]
txt = open(lab + '.m2').read(); hdr = txt.split('\n')[0]
N = int(re.search(r'N=(\d+)', hdr).group(1))
params = eval(re.search(r'famParams = (\{.*\});', txt).group(1).replace('{', '[').replace('}', ']'))
CP = {1: 'z-1', 2: 'z+1', 3: 'z^2+z+1', 4: 'z^2+1', 5: 'z^4+z^3+z^2+z+1', 6: 'z^2-z+1', 8: 'z^4+1', 10: 'z^4-z^3+z^2-z+1', 12: 'z^4-z^2+1'}
m = re.search(r'-- # (z\^.*) = 0', txt); zpoly = m.group(1) if m else CP[N]
rr = re.search(r'-- # r\^2 \+ (\S+) = 0', txt); rpoly = ('r^2+' + rr.group(1)) if rr else 'r'
lines = ['load "nflib.m2";', f'R0 = QQ[z,r]; K = toField(R0/ideal({zpoly}, {rpoly})); use K; zK = z;', f'f = openOut "pts/{lab}{tag}_pts.m";',
         'f << "PTS := [* *]; PV := [* *];" << endl;']
random.seed(int(sys.argv[4]) if len(sys.argv) > 4 else 1000)
for k in range(n):
    vals = {p: '%d/%d' % (random.randint(-60, 60) or 1, random.randint(1, 60)) for p in params}
    if 'u1' in vals: vals['s1'] = '(%s)^2' % vals['u1']
    for c in cons:
        k, ex = c.split('=', 1)
        L = '%d/%d' % (random.randint(1, 30), random.randint(1, 30))
        ex = re.sub(r'\b(p\d+|s1|s2|u1)\b', lambda mm: '(' + vals[mm.group(1)] + ')', ex).replace('L', '(' + L + ')')
        vals[k] = ex
        if k == 'u1': vals['s1'] = '(%s)^2' % ex
    if usq and 's1' in vals and 'u1' not in vals: vals['s1'] = '(%s)^2' % ('%d/%d' % (random.randint(2, 30), random.randint(1, 30)))
    lines.append('vals = hashTable{%s};' % ', '.join('"%s" => %s' % kv for kv in vals.items()))
    lines.append('M = try famMatrix("%s.m2", K, zK, vals) else null;' % lab)
    lines.append('if M =!= null and rank M == 6 then (f << "M0 := ZeroMatrix(K, 6, 16);" << endl; scan(6, i -> scan(16, j -> if M_(i,j) != 0 then f << "M0[" << i+1 << "," << j+1 << "] := K!(" << toString(M_(i,j)) << ");" << endl)); f << "Append(~PTS, M0); Append(~PV, %s);" << endl);' % ('[' + ', '.join('K!(%s)' % vals[p] for p in params) + ']').replace('"', '\\"'))
lines.append('close f;')
open('pts/%s_mk.m2' % lab, 'w').write('\n'.join(lines) + '\n')
r = subprocess.run(['M2', '--script', 'pts/%s_mk.m2' % lab], capture_output=True, text=True)
print(r.stderr[-1500:]); print(open('pts/%s%s_pts.m' % (lab, tag)).read().count('Append'), 'points;', 'params', params)
