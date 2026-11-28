#!/usr/bin/env python3
"""Handoff item 2 (i)/(iii): the stratum of each known algebra's OWN eta, EXACT (eta_lib.locate).
eta read off the KETA lines of classify/known/etas/<name>.log (computed by Magma from omega, exact), written as
exp(2 pi i (e + t P)) with one row of P per free parameter (exponents), e the root-of-unity part."""
import sys, os
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eta_lib import locate, S_of
h = F(1, 2)
ETAS = {   # name: (KETA as printed, e, P)
 'OreExtTypeHI':  ('[ d, -d, -d, -1/d^3 ]', [0, h, h, h], [[1, 1, 1, -3]]),
 'OreExtTypeHII': ('[ d, -d, zeta_4*d, -1/d^3 ]', [0, h, F(1, 4), h], [[1, 1, 1, -3]]),
 # zeta_9^5 + zeta_9^2 = -zeta_9^8 (1 + w = -w^2, w = zeta_9^3)
 'OreExtTypeE1':  ('[ (z9^5+z9^2) d, -z9^2 d, -z9^5 d, -1/d^3 ]', [F(7, 18), F(13, 18), F(1, 18), h], [[1, 1, 1, -3]]),
 'OreExtTypeE2':  ('[ (z9^5+z9^2) d (x3), -z9^3/d^3 ]', [F(7, 18)] * 3 + [F(15, 18)], [[1, 1, 1, -3]]),
 # p + 1 = -p^2, p a primitive cube root of 1
 'OreExtTypeA1/A2/A3': ('[ -d, -p d, (p+1) d, -1/d^3 ]', [h, F(5, 6), F(1, 6), h], [[1, 1, 1, -3]]),
 # r1^2 = -alpha^4: r1 = i alpha^2
 'AlgebraQ':      ('[ r1/alpha^4, -r1/alpha^4, alpha^2, -alpha^2 ]', [F(1, 4), F(3, 4), 0, h], [[-2, -2, 2, 2]]),
 'AlgebraV':      ('[ -r1/alpha^4, r1/alpha^4, alpha^2, -alpha^2 ]', [F(3, 4), F(1, 4), 0, h], [[-2, -2, 2, 2]]),
 # params u = q14, w = q13 q23 q24
 'AlgebraF1 = F(0,-1,-1,2)(0,0,0,0)': ('[ -w/q14^2, -q14^3, -1/q14, -1/w ]', [h] * 4, [[-2, 3, -1, 0], [1, 0, 0, -1]]),
 'OreExtTypeS1dash': ('[ -c^2 d alpha, -b c d, -1/(bcd)^3, -b^2 d/alpha ]', [h] * 4,
                      [[0, 1, -3, 2], [2, 1, -3, 0], [1, 1, -3, 1], [1, 0, 0, -1]]),
 'AlgebraSd1..Sd6': ('[ 1, 1, -1, -1 ]', [0, 0, h, h], []),
}
for k, (s, e, P) in ETAS.items():
    print('%-36s eta = %-44s |S| = %2d  stratum %s' % (k, s, len(S_of([F(x) for x in e], P)),
          ' '.join('st%03d' % int(i) for i in locate(e, P)) or 'none'))
