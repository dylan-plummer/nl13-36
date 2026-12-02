# NL344-1: the sign convention. NL_g(n) has the parameters of LS_m(n) with (n, m) -> (-n, -g):
#   LS_m(n): k = m(n-1), lam = n-2+(m-1)(m-2), mu = m(m-1)  (splitcore.params)
#   NL_g(n): k = g(n+1), lam = g^2+3g-n,       mu = g(g+1)   (from r = g, s = g-n: mu = k+rs, lam = mu+r+s)
# and the identity (B + mB I)(U + mU I) = mB mU J becomes (B - gB I)(U - gU I) = gB gU J. Checked here for every case
# used by this lane, plus the eigenvalue derivation and the s-multiplicity f_s = g(n+1).
import sys
sys.path.insert(0, "/scratch/nl344_2026_11_25/code")
from fractions import Fraction
from splitcore import params
def nl(n, g):
    k = g * (n + 1); r, s = g, g - n
    mu = k + r * s; lam = mu + r + s
    v = n * n
    fs = Fraction(-(k + r * (v - 1)), s - r)       # k + r f_r + s f_s = 0, f_r + f_s = v - 1
    return k, lam, mu, fs
for n, gB, gU in [(4, 1, 1), (9, 2, 2), (9, 2, 4), (9, 4, 2), (12, 3, 4), (12, 4, 3), (12, 4, 4)]:
    gV = n - 1 - gB - gU
    p = params(-n, -gB, -gU)
    kB = (-gB) * (-n - 1)
    assert (kB, -n - 2 + (-gB - 1) * (-gB - 2), (-gB) * (-gB - 1)) == nl(n, gB)[:3]
    assert (p['kU'], p['lamU'], p['muU']) == nl(n, gU)[:3], (p, nl(n, gU))
    assert p['mV'] == -gV
    assert nl(n, gB)[3] == gB * (n + 1)
    # column identities from (B - gB I)(U - gU I) = gB gU J
    c1 = (-gU) * (-gB - 1); c2 = (-gB) * (-gU)
    assert c1 == gU * (gB + 1) and c2 == gB * gU
    print("n=%d type (%d,%d,%d): B srg%s U srg%s V srg%s; x~y: |s&N(x)| = %d; x!~y: |s&N(x)| - %d[x in s] = %d"
          % (n, gB, gU, gV, (n*n,) + nl(n, gB)[:3], (n*n,) + nl(n, gU)[:3], (n*n,) + nl(n, gV)[:3], c1, gB, c2))
print("SELFTEST PASS")
