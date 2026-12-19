"""Exact identities in the ring D of differential operators of K[tau^{+-1}, c] used for the index of the Legendrian (Petkov) type
(Proposition 4.1 of the paper).  Yhat is the operator of Proposition 3.1 of [M3].  For u in K[c]^4 put omega(u, Yhat) = sum u_i(c) Om_ii' Yhat_i'
(functions of c on the left).  Checks, as operators applied to a generic function f(tau, c):
  (P1) omega(gam, Yhat)   = m
  (P2) omega(gam', Yhat)  = m' + tau
  (P3) omega(gam'', Yhat) = -Lam d_tau + Lam/(2 tau) + omega(gam'', Y0)
  (P4) omega(G, Yhat)     = -d_tau (Lam/(2 tau)) d_tau + (1/2)(s d_tau + d_tau s) + (1/tau) d_c + omega(G, Y0) - 3 Lam/(8 tau^3),
       where omega(gam, G) = 1, omega(gam', G) = 0, s = rho_0/tau + rho_1
and the same with the functions of c on the right (R1..R4): the extra term is -omega(u', gam)/tau.
Usage: python check_petkov_identities.py MODEL   (models of solve_h.py: n3, n4odd, n4even, n5a, ...)"""
import sys, sympy as sp
from solve_h import model, cc
c = cc; tau = sp.symbols('tau')
v, Pi, n, mexp = model(sys.argv[1])
Om = Pi.inv(); gam = (Om.T).inv()*sp.Matrix(v)
om = lambda u, w: sp.expand((u.T*Om*w)[0])
assert om(gam, gam.diff(c)) == 0
m = c**(n + 1) + 2*c**2 - 3
def solve2(r0, r1, deg=8):
    un = sp.symbols('w0:%d' % (4*(deg + 1))); w = sp.Matrix([sum(un[i*(deg + 1) + k]*c**k for k in range(deg + 1)) for i in range(4)])
    eqs = sp.Poly(om(gam, w) - r0, c).coeffs() + sp.Poly(om(gam.diff(c), w) - r1, c).coeffs()
    s = sp.solve(eqs, un, dict=True)[0]; return w.subs(s).subs({u: 0 for u in un})
y0 = solve2(m, sp.diff(m, c)); E = solve2(0, 1); G = solve2(1, 0)
Lam = om(gam.diff(c), gam.diff(c, 2))
r0, r1, r2, r3 = om(y0.diff(c), gam.diff(c)), om(E.diff(c), gam.diff(c)), om(y0.diff(c), E), om(E.diff(c), E)
Y0 = y0 + tau*E - (r2 + r3*tau/2)*gam; Y1 = gam.diff(c) - (r0/tau + r1)*gam
f = sp.Function('f')(tau, c)
def Yhat(i, g):
    return (sp.diff(Lam*gam[i]/(2*tau)*sp.diff(g, tau), tau) + (Y1[i]*sp.diff(g, tau) + sp.diff(Y1[i]*g, tau))/2
            - gam[i]/tau*sp.diff(g, c) - gam[i].diff(c)/(2*tau)*g + Y0[i]*g + 3*Lam*gam[i]/(8*tau**3)*g)
def left(u):  return sum(u[i]*Om[i, k]*Yhat(k, f) for i in range(4) for k in range(4))
def right(u): return sum(Om[i, k]*Yhat(k, u[i]*f) for i in range(4) for k in range(4))
z = lambda e: sp.simplify(sp.expand(e)) == 0
s = r0/tau + r1
g1, g2 = gam.diff(c), gam.diff(c, 2)
rhs = {1: m*f, 2: (sp.diff(m, c) + tau)*f,
       3: -Lam*sp.diff(f, tau) + Lam/(2*tau)*f + sp.expand((g2.T*Om*Y0)[0])*f,
       4: -sp.diff(Lam/(2*tau)*sp.diff(f, tau), tau) + (s*sp.diff(f, tau) + sp.diff(s*f, tau))/2 + sp.diff(f, c)/tau + sp.expand((G.T*Om*Y0)[0])*f - 3*Lam/(8*tau**3)*f}
us = {1: gam, 2: g1, 3: g2, 4: G}
print('model', sys.argv[1], '| n =', n, '| deg gamma =', max(sp.degree(e, c) for e in gam if e != 0), '| deg Lam =', sp.degree(Lam, c))
for k in (1, 2, 3, 4):
    u = us[k]; extra = -om(u.diff(c), gam)/tau*f
    print('  (P%d) left:' % k, z(left(u) - rhs[k]), '| (R%d) right:' % k, z(right(u) - rhs[k] - extra), flush=True)
print('  omega(gam, G) =', om(gam, G), ' omega(gam\', G) =', om(g1, G), ' omega(gam\'\', gam) =', om(g2, gam), ' omega(gam\'\'\', gam) - Lam =', sp.expand(om(gam.diff(c, 3), gam) - Lam))
