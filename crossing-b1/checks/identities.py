"""Independent symbolic checks for the equations of the crossing paper."""
import sympy as sp

if not __debug__:
    raise SystemExit("Run without -O. These identities are assertions.")


def verify(name, *differences):
    for expression in differences:
        residue = sp.factor(sp.cancel(expression))
        if residue != 0:
            raise AssertionError(f"{name}: {residue}")
    print("ok", name)


x, y, u, v, B, t, a, m, d, mu, nu, eta, ep, w = sp.symbols(
    "x y u v B t a m d mu nu eta eta_prime w"
)
p, r, R = 2*B - 1, 1 - B, 2*B/(2*B - 1)
P = -y + B*x**2 + a*x + m*y**2
Q = x*(1+y) + d*x**2 + mu*y**2 + nu*y
base = {a: 0, m: 0, mu: 0, nu: 0, d: 0}
P0, Q0 = P.subs(base), Q.subs(base)
parabola = p*x**2/2 - 1/(2*B)
verify("marked conic and orientation",
       (Q0 - sp.diff(parabola, x)*P0).subs(y, parabola),
       P0.subs(y, parabola) - x**2/2 - 1/(2*B))

# Infinitesimal shears after translation. Work in the target plane.
X, Y = sp.symbols("X Y")
sub = {x: (X-u*Y)/(1-u*v), y: (Y-v*X)/(1-u*v)}
Pnew = (P0 + u*Q0).subs(sub)
Qnew = (Q0 + v*P0).subs(sub)


def row(expr, monomial):
    return [sp.Poly(sp.diff(expr, s).subs({u: 0, v: 0}), X, Y).coeff_monomial(monomial)
            for s in (u, v)]


p_row = row(Pnew, X*Y)
critical = sp.Matrix([p_row, row(Qnew, Y)])
right = sp.Matrix([p_row, row(Qnew, X**2)])
verify("two shear Jacobians",
       *list(critical - sp.Matrix([[1-2*B, 0], [-1, -1]])),
       *list(right - sp.diag(1-2*B, B-1)))
ell0, n0, j0, omega = sp.symbols("ell0 n0 j0 omega", nonzero=True)
verify("time and space normalization",
       (ell0*(n0/j0)/((omega/j0)*omega)+1).subs(ell0, -omega**2/n0),
       n0*(omega/j0)/((n0/j0)*omega)-1, j0*(omega/j0)/omega-1)


def lie(g):
    return sp.diff(g, x)*P + sp.diff(g, y)*Q


# Differentiate the chart directly, allowing nu for the right-hand shear.
chart = {x: -v/t, y: (1-t)/t}
t_dot = lie(1/(1+y)).subs(chart)
v_dot = lie(-x/(1+y)).subs(chart)
verify("reciprocal height and horizontal velocity",
       t_dot - (v-d*v**2-mu*(1-t)**2-nu*t*(1-t)),
       t*v_dot - (v*t_dot + t*(1-t)-m*(1-t)**2-B*v**2+a*t*v))

ell = 1-2*d*eta
j = d/ell
C0 = t*(1-t)-m*(1-t)**2-B*eta**2+a*t*eta
C1 = a*t-2*B*eta
A = C0/ell
Pturn = eta-t*ep+(C1+j*C0)/ell
rate = 1+(-B+j*C1+j**2*C0)/ell
c = (1-rate)/ell
replace_turn = {v: eta+w, mu: (eta-d*eta**2-nu*t*(1-t))/(1-t)**2}
ldot = sp.cancel(t_dot.subs(replace_turn))
force = sp.cancel(t*v_dot.subs(replace_turn))
energy_direct = w*(force/ldot - t*ep)
energy_split = A + Pturn*w + rate*w**2 - d*c*w**3/(1-j*w)
verify("full rational energy equation, including cubic term",
       ldot-ell*w*(1-j*w), energy_direct-energy_split,
       force.subs(w, 0)*ell - ell**2*A)
eps, c0, j1 = sp.symbols("eps c0 j1")
G = c0*u*(3-2*eps*j1*u)/(1-eps*j1*u)**2
verify("energy derivatives on each branch",
       sp.diff(c0*u**3/(1-eps*j1*u), u)/u - G,
       sp.diff(G, u)-c0*(3-eps*j1*u)/(1-eps*j1*u)**3)

eta_right = mu*(1-t)**2+nu*t*(1-t)
Pright = Pturn.subs({d: 0, eta: eta_right, ep: sp.diff(eta_right, t)})
expected = [-p*mu, a-2*B*(nu-2*mu), (1+2*B)*(nu-mu)]
verify("right chart and coefficient rank",
       Pright-sum(q*t**i for i, q in enumerate(expected)),
       sp.Matrix(expected).jacobian([a, mu, nu]).det() - p*(1+2*B))
verify("right chart moment gap",
       R*(p+sp.Rational(1, 2))/(p+2)-R/2 - R*(p-1)/(2*(p+2)))
rho2 = 2*t/p*(1-t/R)
verify("zero energy and cancellation on the regular arc",
       t*sp.diff(rho2/2, t)-2*r*rho2/2-t*(1-t),
       B*rho2 - t*(1/p+1-t))

# First-order jet on the path with k held fixed. The linear eta term
# comes from implicit differentiation of eta-d*eta^2=mu*(1-t)^2.
theta, a1, n1, k = sp.symbols("theta a1 n1 k")
v0 = theta*n1
path = {d: theta, a: theta*a1, mu: v0-theta*v0**2,
        m: -k*(1-2*theta*v0)-B*v0**2}
verify("fixed k and nullcline",
       (A.subs({t: 0, eta: v0})).subs(path)-k,
       v0-theta*v0**2-path[mu])
eta_jet = theta*n1*(1-t)**2
path.update({eta: eta_jet, ep: sp.diff(eta_jet, t)})
Ak = t*(1-t)+k*(1-t)**2
psi = a1*t+Ak+n1*(-p*(1-t)**2+2*t*(1-t))
verify("variation in the five-parameter chart",
       A.subs(path).subs(theta, 0)-Ak,
       sp.diff(A.subs(path), theta).subs(theta, 0),
       sp.diff(Pturn.subs(path), theta).subs(theta, 0)-psi,
       sp.diff(rate.subs(path), theta).subs(theta, 0),
       c.subs(path).subs(theta, 0)-B,
       sp.diff(energy_split.subs(path), theta).subs(theta, 0)
       - w*(psi-B*w**2))

# The weight t^(p-2) rho_B gives beta parameters p-1/2 and 3/2
# on t/R. Use the beta recurrence with both consecutive moments.
g = -p+(2*p+2)*t-(p+2)*t**2
G0 = -(3*p-1)/(2*p*(2*p-1))
m01 = (p+1)/(R*(p-sp.Rational(1, 2)))
m21 = R*(p+sp.Rational(1, 2))/(p+2)
eta0, shift = sp.symbols("eta0 shift")
psi_k0 = psi.subs({k: 0, a1: 1/p-n1*G0+eta0})
verify("zero moment and three-term displacement for comparable turns",
       m01 - p/(p-sp.Rational(1, 2)),
       -p*m01+2*p+2-(p+2)*m21-G0,
       psi_k0-B*(rho2-2*shift)-(eta0*t+2*B*shift+n1*(g-G0*t)),
       G0.subs(B, sp.Rational(17, 16)) + sp.Rational(38, 45))

# Chain rules. Here t and E are independent symbols. The vector fields
# below are total differentiations with the prescribed jets.
E, M, N, N2 = sp.symbols("E M N N2")
f = sp.Function("f")(t, E)
fE, ft = sp.diff(f, E), sp.diff(f, t)


def scaled_derivative(g):
    return t*sp.diff(g, t) + N*sp.diff(g, E) + N2*sp.diff(g, N)


F = sp.Function("F")(E)
B1 = sp.Function("B_1")(t, E)
verify("scaled second variation and cancellation of the autonomous part",
       scaled_derivative(fE*N+t*ft) - (fE*N2 + sp.diff(fE, E)*N**2
       + 2*t*sp.diff(fE, t)*N + t*ft + t**2*sp.diff(ft, t)),
       sp.diff(F+t*B1, E)*M-sp.diff(F, E)*(F+t*B1)
       - (t*sp.diff(B1, E)*M-sp.diff(F, E)*(F+t*B1-M)))
H = sp.symbols("H")
g = sp.Function("g")(t, E)


def fixed_derivative(q):
    return M*sp.diff(q, E) + M*H*sp.diff(q, M) + (fE-H)*M*sp.diff(q, N)


verify("turn and fixed-height derivatives for variation-bounds.md",
       scaled_derivative(scaled_derivative(g))
       - (t*sp.diff(g, t)+t**2*sp.diff(g, t, 2)+2*t*N*sp.diff(g, t, E)
          + N**2*sp.diff(g, E, 2)+N2*sp.diff(g, E)),
       fixed_derivative(t*sp.diff(g, t)+N*sp.diff(g, E))
       - M*(t*sp.diff(g, t, E)+N*sp.diff(g, E, 2)+(fE-H)*sp.diff(g, E)),
       fixed_derivative(sp.diff(g, E)*M)
       - (sp.diff(g, E, 2)*M**2+H*M*sp.diff(g, E)))

# Right-hand scaling and the limiting functions.
b, z, h, rate_abs, W, A1, C = sp.symbols("b z h e W A1 C", positive=True)
Vb2 = (1-sp.exp(-2*b*z))/b
scaled_force = k - rate_abs*W**2*v**2 + eps*d*(A1*W**2*W*v
               - c0*W**3*v**3/(1-eps*j1*W*v))
verify("equatorial scaling and limiting speed",
       (scaled_force/k).subs(k, rate_abs*W**2)
       - (1-v**2+eps*d*W/rate_abs*(A1*v-c0*v**3/(1-eps*j1*W*v))),
       sp.diff(Vb2, z)/2-1+b*Vb2,
       sp.limit(Vb2, b, 0)-2*z)
Fcrit = C-2*sp.pi*v**2+2*A1*v**3/3-2*v**5/5
psi_critical = psi.subs({B: 1, k: h**3, a1: 1-33*h**2/5, n1: h**3-7*h**2})
verify("profile and rational-field integrand",
       sp.diff(Fcrit, v)/v - (-4*sp.pi+2*A1*v-2*v**3),
       psi_critical-t*(2-t)-h**2*(7-sp.Rational(173, 5)*t+21*t**2)
       - h**3*(2*t-2*t**2))
print("Symbolic identities passed. No analytic bound is inferred by this test.")
