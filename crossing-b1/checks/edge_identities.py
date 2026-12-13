"""Check the exact curve's algebra and two limiting displacement formulas."""
import sympy as s

if not __debug__:
    raise SystemExit("Run without -O. All tests are assertions.")


def check(title, *terms):
    for term in terms:
        residue = s.factor(s.cancel(term))
        if residue != 0:
            raise AssertionError((title, residue))
    print("ok", title)


# Equilibrium matching. Use the two roots and a third root as independent
# data first, then impose the balanced-root conditions.
x, y, z, W, v, P = s.symbols("x y z W v P")
chi = 3*x*y
factored = z*(x-v)*(v+y)*(v+W)
poly = 1-v**2+z*(chi*v-v**3)
difference = s.Poly(factored-poly, v)
check("matched cubic and two regularized integrands",
      difference.nth(0)-(z*x*y*W-1),
      difference.nth(1)-z*((x-y)*W-2*x*y),
      difference.nth(2)-(1+z*(x-y-W)), difference.nth(3),
      v*(chi/v-3*v-chi/x+3*x)-3*(x-v)*(v+y),
      v*(chi/v-3*v-chi/y+3*y)-3*(y-v)*(v+x))
check("equilibrium product",
      (1+z*(2*z*P**2-1/(z*P)))*P-(P+2*z**2*P**3-1))

# Derive the matched coefficient from independent power series of BOTH
# roots and the two integrals, with no numerical root finder.
p2, p4 = s.symbols("p2 p4")
prod = 1+p2*z**2+p4*z**4
series_residual = s.expand(prod+2*z**2*prod**3-1)
solutions = s.solve([series_residual.coeff(z, 2), series_residual.coeff(z, 4)],
                    [p2, p4], dict=True)
assert solutions == [{p2: -2, p4: 12}]
prod = prod.subs(solutions[0])
center = s.series(s.sqrt(prod+z**2*prod**4), z, 0, 5).removeO()
vp, vm = (s.series(center+sign*z*prod**2, z, 0, 5).removeO() for sign in [1, -1])
plus = s.series(3*s.log(1+z*prod*vp)/z, z, 0, 4).removeO()
minus = s.series(-3*s.log(1-z*prod*vm)/z, z, 0, 4).removeO()
check("cubic integral coefficient -19",
      plus+minus-6+19*z**2, plus.subs(z, -z)-minus)

# Zero-amplitude polynomial identities, including the singular endpoint.
B, t, w, n, a1 = s.symbols("B t w n a1", positive=True)
e, p = B-1, 2*B-1
k = e*w**2
L, N = 2*(1-2*k)/p, (1-k)/B
S = w**2+L*t-N*t**2
Ak = t*(1-t)+k*(1-t)**2
psi = a1*t+Ak+n*(-p*(1-t)**2+2*t*(1-t))
q1 = a1+1-2*k+(2*p+2)*n-B*L
check("limiting speed, moment and endpoint cancellation",
      t*s.diff(S, t)/2 - Ak+e*S,
      (psi-B*S-2*B*w**2-q1*t+(p+2)*n*t**2).subs(n, (k-3*B*w**2)/p),
      (L+s.diff(S, t))/2-(L-N*t))

h, b, bc = s.symbols("h b bc", positive=True)
B1, w1, k1 = 1+b*h, h/s.sqrt(b), h**3
p1 = 2*B1-1
L1, N1 = 2*(1-2*k1)/p1, (1-k1)/B1
arc = (L1/(2*s.sqrt(N1))*(s.pi-s.atan(2*s.sqrt(N1)*w1/L1)) - w1)
Hmain = 6*B1/b**s.Rational(3, 2)-4*B1*arc
jet = s.series(Hmain, h, 0, 2).removeO().expand()
slope = -jet.coeff(h, 1)/s.diff(jet.coeff(h, 0), b)
check("linear term in H and the 17/9 correction",
      jet.coeff(h, 0) - 6/b**s.Rational(3, 2) + 4*s.pi,
      jet.coeff(h, 1) - 14/s.sqrt(b) - 2*s.pi*b,
      slope.subs({b: bc, s.pi: 3/(2*bc**s.Rational(3, 2))}) - 17*bc**2/9)

# On the elliptic side use the energy, including the term t^(2r).
r, kap, turn, yy, tau = s.symbols("r kap turn yy tau", positive=True)
B2, k2 = 1-r, r**3*kap**2
p2 = 1-2*r
L2, N2 = 2*(1-2*k2)/p2, (1-k2)/B2
A2 = t*(1-t)+k2*(1-t)**2
energy = L2*t-N2*t**2-r**2*kap**2+r**2*yy*tau
coordinate = (r**2*kap**2-L2*turn+N2*turn**2)/(r**2*turn**(2*r))
n2 = (k2-6*r**2*kap)/p2
psi2 = (1/p2-r**2/(2*s.pi))*t+A2+n2*(-p2*(1-t)**2+2*t*(1-t))
error = s.factor((psi2-B2*energy)/r**2 - 6*kap-B2*kap**2+B2*yy*tau+t/(2*s.pi))
check("moving elliptic limit and its four test energies",
      (t*s.diff(energy, t)+2*r*tau*s.diff(energy, tau))/2-A2-r*energy,
      (-turn*s.diff(coordinate, turn)-2*A2.subs(t, turn)*turn**(-2*r)/r**2)
      .powsimp(force=True),
      error.subs(kap, 0), error.subs(t, 0))
assert s.denom(s.cancel(error/(kap*t))).subs({r: 0, kap: 0}) != 0
for test, sign in [(-1, 1), (0, -1), (1, 1), (4, -1)]:
    pos = max(0, test)
    value = -s.Rational(1, 2)-2*s.pi*test+3*s.pi*pos-2*pos**s.Rational(3, 2)
    for limit in (3, s.Rational(22, 7)):
        assert sign*value.subs(s.pi, limit) > 0
print("Edge identities passed. Analytic estimates are proved separately.")
