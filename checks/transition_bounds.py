"""Exact comparisons for the prescribed path and the two limiting constants.

Only rational arithmetic and formal polynomial operations are used.
The interval proof, implicit function argument and loss law are in Section 10.
"""
from fractions import Fraction as Q

import sympy as sp

if not __debug__:
    raise SystemExit("Run without -O. These checks use assertions.")


def atan_bounds(inverse, count=20):
    """For inverse>1 bound atan(1/inverse) by consecutive partial sums."""
    assert inverse > 1 and count % 2 == 0
    x = Q(1, inverse)
    low = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(count))
    return low, low+x**(2*count+1)/(2*count+1)


# Machin's identity. tan(4 atan(1/5)) = 120/119. Subtracting atan(1/239)
# gives tangent 1 with angle in (0, pi/2), since 4 atan(1/5) < 4/5.
double = 2*Q(1, 5)/(1-Q(1, 5)**2)
quadruple = 2*double/(1-double**2)
assert quadruple == Q(120, 119)
assert (quadruple-Q(1, 239))/(1+quadruple/239) == 1
a, aa = atan_bounds(5)
c, cc = atan_bounds(239)
pi_low, pi_high = 16*a-4*cc, 16*aa-4*c
assert 3 < pi_low < pi_high < Q(22, 7)

# On 1/5 <= b <= 3/10, b^(5/2) P_dagger(1/sqrt(b)) is
# 7b-1 - 2*pi*(1-b/5)*b^(3/2), a difference of positive terms.
def signed_difference(b, pi):
    assert Q(1, 5) <= b <= Q(3, 10)
    return (7*b-1)**2 - 4*pi**2*(1-b/5)**2*b**3


assert signed_difference(Q(1, 5), Q(3)) < 0
for b in (Q(1, 4), Q(3, 10)):
    assert signed_difference(b, Q(22, 7)) > 0
low, high = Q("0.2485582316533990"), Q("0.2485582316533991")
assert signed_difference(low, pi_low) < 0 < signed_difference(high, pi_high)
print("0.2485582316533990 < b_dagger < 0.2485582316533991")
low, high = Q("0.6108870577108571"), Q("0.6108870577108572")
assert (2*pi_high)**2*low**3 < 9 < (2*pi_low)**2*high**3
print("0.6108870577108571 < b_c      < 0.6108870577108572")

# The three persistent tests in speed, including b in [-1/32,0].
u, v, b = sp.symbols("u v b", positive=True)
basic = (7-3*u**2)*(v**2-u**2)
at_one = sp.integrate(basic.subs(v, 1)*(1+u**2/2), (u, 0, 1))
assert at_one == sp.Rational(64, 15)+sp.Rational(8, 21) < sp.Rational(24, 5)
assert 1 + Q(1, 2) - Q(3, 10)*(1+Q(1, 2)) >= 1
assert Q(1, 5) > Q(1, 4)**2
sqrt3_low, sqrt3_high = Q(19, 11), Q(7, 4)
assert sqrt3_low**2 < 3 < sqrt3_high**2 and Q(3, 2)**2 < Q(7, 3)
assert sqrt3_high-Q(3, 2) == Q(1, 4)
assert (52*sqrt3_low-28*Q(22, 7))/5 > Q(1, 3)
R1 = basic.subs(v, sp.sqrt(3))*u**2
assert sp.integrate(R1, (u, 0, sp.sqrt(3))) == 132*sp.sqrt(3)/35
assert 6 < 132*sqrt3_low/35 < 132*sqrt3_high/35 < 7
assert sp.expand((3*u**2-7)*(3-u**2)
                 + 3*(u**2-sp.Rational(8, 3))**2) == sp.Rational(1, 3)
assert 1/(1-3*Q(3, 10)) <= 10 and 6-9*Q(1, 4) > 0
assert Q(1, 3)-(7+Q(1, 4))/32 > 0
print("Three sign tests +,-,+ on -1/32 <= b <= 3/10 checked.")

# Cancellation under the integral at v=b^(-1/2), and recovery of the
# same polynomial directly from the two masses on the limiting orbit.
V = sp.symbols("V", positive=True)
C = 2*sp.pi/5
P = C-2*sp.pi*V**2+7*V**3-V**5
endpoint = sp.cancel(basic.subs(v, V)/(1-u**2/V**2))
assert sp.expand(endpoint - V**2*(7-3*u**2)) == 0
assert sp.simplify(C-2*sp.pi*V**2+sp.integrate(endpoint, (u, 0, V))-P) == 0
assert sp.expand(sp.diff(P, V)/V+4*sp.pi-21*V+5*V**3) == 0
assert 21-15*Q(10, 3) < 0 and -4*3+21*2-5*8 < 0
from_moments = 2*(7-V**2)*(sp.pi+V**3/2)+(sp.Rational(2, 5)-14)*sp.pi
assert sp.expand(from_moments-P) == 0

h, t = sp.symbols("h t", positive=True)
B, k = 1+b*h, h**3
p = 2*B-1
n1, a1 = (k-7*h**2)/p, 1/p-33*h**2/5
S = h**2/b+2*(1-2*k)*t/p-(1-k)*t**2/B
psi = a1*t + t*(1-t)+k*(1-t)**2 + n1*(-p*(1-t)**2+2*t*(1-t))
poly = sp.cancel((psi-B*S)/h**2)
assert sp.simplify(poly.subs(h, 0) -
                   (7-1/b+(sp.Rational(2, 5)-35)*t+21*t**2)) == 0
assert sp.cancel(-p*n1*b/h**2 + b*h - 7*b) == 0
print("Endpoint polynomial from both integrals and the selected field verified.")
