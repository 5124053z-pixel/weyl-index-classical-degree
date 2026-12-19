"""Solve hypothesis (H) of the paper for a Legendrian curve gamma (given through the functions v_0..v_3 = omega(gamma, e_i))
with base coordinate c = x^j q + 1/x (R = 0) and tau = x^-n.
Unknowns: a polynomial section C_i in Q[x,q] (x-degree <= Dx, q-degree <= Dq) of the family f_y(c) = sum y_i v_i(c) - m(c)
with f(c) = 0, f'(c) = x^-n, and the free coefficients of m.  The conditions are linear; they are solved exactly over Q.
The section is made Lagrangian afterwards, by one integration, in check_commutators.py.
Usage: python solve_h.py MODEL Dx Dq [j]     (MODEL: see model() below; j defaults to 0)
For j >= 1 take Dx large and Dq small, e.g. fam_5_1 11 19 1 and fam_7_2 24 14 2; for j = 0, (Dx, Dq) = (3n-4, 5n-6) suffices
in the examples of the paper."""
import sys, time, pickle, sympy as sp
from sympy.polys.matrices import DomainMatrix
T0 = time.time(); R = sp.Rational
x, q, cc = sp.symbols('x q c')
def wr(a, b): return sp.expand(a*sp.diff(b, cc) - b*sp.diff(a, cc))
def model(name):
    if name == 'n3':                       # degrees 0,2,3,5
        v1, v2 = cc**2, cc**3 + cc; n, mexp = 3, [4, 1]
    elif name == 'n4even':                 # degrees 0,2,4,6
        v1, v2 = cc**2, cc**4 + cc; n, mexp = 4, [5, 3, 1]
    elif name == 'n4even0':                # degrees 0,2,4,6, monomial (not immersed)
        v1, v2 = cc**2, cc**4; n, mexp = 4, [5, 3, 1]
    elif name == 'n5a':                    # degrees 0,2,5,7
        v1, v2 = cc**2, cc**5 + cc; n, mexp = 5, [6, 4, 3, 1]
    elif name == 'n5b':                    # degrees 0,3,4,7 (needs j = 1)
        v1, v2 = cc**3 + cc, cc**4 + cc**2; n, mexp = 5, [6, 5, 2, 1]
    elif name == 'n5c':                    # degrees 0,3,4,7, another deformation
        v1, v2 = cc**3 + cc, cc**4 + cc; n, mexp = 5, [6, 5, 2, 1]
    elif name == 'n6a':                    # degrees 0,2,6,8
        v1, v2 = cc**2, cc**6 + cc; n, mexp = 6, [7, 5, 4, 3, 1]
    elif name.startswith('fam'):           # fam_n_j: the family of the paper, degrees 0, j+2, n-j, n+2 (base c = x^j q + 1/x)
        n, j_ = [int(s) for s in name.split('_')[1:]]
        v1, v2 = cc**(j_ + 2), cc**(n - j_) + cc; mexp = [e for e in range(n + 1, 0, -1) if e not in (j_ + 2, n - j_)]
    elif name in ('n4odd', 'n5odd'):
        v1 = v2 = cc; n = 0; mexp = []
    elif name == 'n2':                     # degrees 0,1,3,4 (n = 2; not solvable)
        v1, v2 = cc, cc**3 + cc**2; n, mexp = 2, [2]
    v0 = sp.Integer(1)
    if name == 'n4odd':                    # degrees 1,3,4,6 (Petkov's type)
        v0, v1, v2, n, mexp = cc, cc**3 + 1, cc**4 + 1, 4, [5, 2, 0]
    if name == 'n5odd':                    # degrees 1,3,5,7
        v0, v1, v2, n, mexp = cc, cc**3 + 1, cc**5 + 1, 5, [6, 4, 2, 0]
    w = wr(v1, v2)
    if v0 == 1: v3 = sp.integrate(w, cc)
    else:                                  # v0 = c: W(c, v3) = c^2 (v3/c)' = kap*w
        assert sp.expand(w).coeff(cc, 1) == 0 and sp.expand(w).coeff(cc, 0) == 0
        v3 = sp.expand(cc*sp.integrate(sp.expand(w/cc**2), cc))
    v3 = sp.expand(v3/sp.LC(v3, cc))
    kap = sp.LC(wr(v0, v3), cc)/sp.LC(w, cc)          # W(v0, v3) = kap * W(v1, v2)
    assert sp.expand(wr(v0, v3) - kap*w) == 0
    v = [v0, v1, v2, v3]
    Pi = sp.zeros(4, 4); Pi[0, 3], Pi[3, 0], Pi[1, 2], Pi[2, 1] = 1, -1, -kap, kap
    return v, Pi, n, mexp
if __name__ == '__main__':
    name = sys.argv[1]; Dx = int(sys.argv[2]); Dq = int(sys.argv[3])
    v, Pi, n, mexp = model(name)
    assert sp.expand(sum(Pi[i, j]*v[i]*sp.diff(v[j], cc) for i in range(4) for j in range(4))) == 0
    Om = Pi.inv(); gam = (Om.T).inv()*sp.Matrix(v)
    Lam = sp.factor((gam.diff(cc).T*Om*gam.diff(cc, 2))[0])
    print('model', name, '| V =', v, '| n =', n, '| Lam =', Lam, '| deg gamma =', max(sp.degree(g, cc) for g in gam), flush=True)
    mons = [(j, k) for j in range(Dx + 1) for k in range(Dq + 1)]
    unk = []; C = []
    for i in range(4):
        cs = [sp.Symbol('a%d_%d_%d' % (i, j, k)) for j, k in mons]; unk += cs
        C.append(sum(s*x**j*q**k for s, (j, k) in zip(cs, mons)))
    ms = [sp.Symbol('m%d' % e) for e in mexp]; unk += ms
    m = sum(s*cc**e for s, e in zip(ms, mexp))
    jj = int(sys.argv[4]) if len(sys.argv) > 4 else 0      # base coordinate c = x^jj q + 1/x
    at = lambda e: e.subs(cc, x**jj*q + 1/x)
    f = lambda k: sum(C[i]*at(sp.diff(v[i], cc, k)) for i in range(4)) - at(sp.diff(m, cc, k))
    N = max(sp.degree(vi, cc) for vi in v); M = 3*N + 3; eqs = []
    def need_zero(e):
        eqs.extend(sp.Poly(sp.expand(e*x**M), x, q).coeffs())
    def need_poly(e):
        eqs.extend(co for (j, k), co in sp.Poly(sp.expand(e*x**M), x, q).terms() if j < M)
    need_zero(f(0)); need_zero(f(1) - x**(-n)); f2 = f(2)
    for j in range(4):
        E = -at(sp.diff(gam[j], cc)) + x**n*at(gam[j])*f2       # coefficient of U = (x^(n+1)/n) (p - z (jj q/x - x^(-jj-2)))
        need_poly(x**(n + 1)*E); need_poly(-E*x**(n + 1)*(jj*q/x - x**(-jj - 2)) - n*x**(n - jj)*at(gam[j]))
        need_poly(x**(3*n - 2 - 2*jj)*at(Lam*gam[j]))        # quadratic part (independent of the unknowns)
    if any(e != 0 and not e.free_symbols for e in eqs): sys.exit('quadratic part is not polynomial: deg Lam + deg gamma > 3n - 2')
    eqs = [e for e in eqs if e != 0]
    print('unknowns %d, equations %d (%.0fs)' % (len(unk), len(eqs), time.time() - T0), flush=True)
    A, bvec = sp.linear_eq_to_matrix(eqs, unk)
    Rr, piv = DomainMatrix.from_Matrix(A.row_join(bvec)).convert_to(sp.QQ).rref()
    bad = len(unk) in piv
    print('rank %d | SOLVABLE: %s (%.0fs)' % (len(piv), not bad, time.time() - T0))
    if not bad:
        Rm = Rr.to_Matrix(); free = [k for k in range(len(unk)) if k not in piv]
        sol = {unk[p_]: -sum(Rm[r, k]*unk[k] for k in free) + Rm[r, len(unk)] for r, p_ in enumerate(piv)}
        print('solution space dimension %d | m coefficients:' % len(free), {str(s): sol.get(s, 'free') for s in ms})
        pickle.dump((sol, [str(u) for u in unk], [str(unk[k]) for k in free]), open('sol_%s_%d_%d%s.pkl' % (name, Dx, Dq, '_j%d' % jj if jj else ''), 'wb'))
