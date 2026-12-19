"""Exact check of the identities used for the upper bound of the index (Proposition 2.1 of the paper).
Algebra: K[hbar][z, z^-1]<s>, [s, z] = hbar.  Elements: dict {(k, i, m): Fraction} = coefficient of z^k s^i hbar^m.
W = z^-1 g(s),  P = W^2 + s + hbar/(2z),  Q = z + sum_j h_j(s) W P^j,
H(s, lam) = sum_k 2(k+1)/(2k+1) g^[k+1](lam) (s - lam)^k = sum_j h_j(s) lam^j.
Checks:  (I0) [P, Q] = hbar
         (I2) g(s) W - sum_j s h_j(s) W P^j = z P - s Q + hbar/2
         (I3) W Q = g(s) + sum_j h_j(s) (P - s) P^j
Usage: python check_identities.py            (d = 1..4, several g each)"""
from fractions import Fraction as Fr
from math import comb
import sympy as sp, random, sys

def add(a, b, c=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + c*v
        if r[k] == 0: del r[k]
    return r
def ff(b, m):                       # falling factorial b(b-1)...(b-m+1), b may be negative
    r = 1
    for t in range(m): r *= (b - t)
    return r
def mul(a, b):
    r = {}
    for (k1, i1, m1), v1 in a.items():
        for (k2, i2, m2), v2 in b.items():
            # s^i1 z^k2 = sum_m C(i1, m) ff(k2, m) hbar^m z^(k2-m) s^(i1-m)
            for m in range(i1 + 1):
                c = comb(i1, m)*ff(k2, m)
                if c == 0: continue
                key = (k1 + k2 - m, i1 + i2 - m, m1 + m2 + m)
                r[key] = r.get(key, 0) + v1*v2*c
    return {k: v for k, v in r.items() if v != 0}
def mono(k=0, i=0, m=0, c=1): return {(k, i, m): Fr(c)}
def poly_s(coeffs):                 # sum c_i s^i
    return {(0, i, 0): Fr(c) for i, c in enumerate(coeffs) if c != 0}
def power(a, n):
    r = mono()
    for _ in range(n): r = mul(r, a)
    return r

def run(gc):
    d = len(gc) - 1
    S, LAM = sp.symbols('S LAM')
    g = sum(sp.Rational(c.numerator, c.denominator)*S**i for i, c in enumerate(gc))
    H = sp.expand(sum(sp.Rational(2*(k + 1), 2*k + 1)*sp.diff(g, S, k + 1).subs(S, LAM)/sp.factorial(k + 1)*(S - LAM)**k for k in range(d)))
    Hp = sp.Poly(H, LAM, S)
    h = {}                          # h[j] = list of coefficients in S
    for (j, i), c in Hp.terms():
        h.setdefault(j, [0]*d)[i] = Fr(int(c.p), int(c.q))
    gs = poly_s(gc); zi = mono(-1); z = mono(1); s = mono(0, 1); hb = mono(0, 0, 1)
    W = mul(zi, gs)
    P = add(add(mul(W, W), s), mul(hb, zi), Fr(1, 2))
    Pj = [power(P, j) for j in range(d + 1)]
    Q = dict(z)
    for j, hc in h.items(): Q = add(Q, mul(mul(poly_s(hc), W), Pj[j]))
    comm = add(mul(P, Q), mul(Q, P), -1)
    I0 = add(comm, hb, -1)
    lhs2 = mul(gs, W)
    for j, hc in h.items(): lhs2 = add(lhs2, mul(mul(mul(s, poly_s(hc)), W), Pj[j]), -1)
    rhs2 = add(add(mul(z, P), mul(s, Q), -1), hb, Fr(1, 2))
    I2 = add(lhs2, rhs2, -1)
    rhs3 = dict(gs)
    for j, hc in h.items(): rhs3 = add(rhs3, mul(mul(poly_s(hc), add(P, s, -1)), Pj[j]))
    I3 = add(mul(W, Q), rhs3, -1)
    # leading coefficients in s^d used in the argument
    lead3 = gc[d] - h[0][d - 1]
    print('d=%d g=%s | [P,Q]-hbar: %d terms | I2 residual: %d terms | I3 residual: %d terms | s^d coefficient %s (expected %s)'
          % (d, [str(c) for c in gc], len(I0), len(I2), len(I3), lead3, -gc[d]/(2*d - 1)), flush=True)
    return len(I0) == 0 and len(I2) == 0 and len(I3) == 0 and lead3 == -gc[d]/(2*d - 1)

random.seed(1)
ok = True
tests = [[Fr(0), Fr(1)], [Fr(2, 3), Fr(-5, 7)], [Fr(0), Fr(1), Fr(3)], [Fr(1, 2), Fr(-3), Fr(5, 4)], [Fr(0), Fr(1), Fr(0), Fr(-5)],
         [Fr(0), Fr(1), Fr(1), Fr(-10, 3)], [Fr(7), Fr(-2, 5), Fr(3), Fr(11, 6)], [Fr(0), Fr(1), Fr(0), Fr(0), Fr(7)], [Fr(1), Fr(2), Fr(-3), Fr(1, 2), Fr(-4, 9)]]
for gc in tests: ok &= run(gc)
print('ALL OK:', ok)
