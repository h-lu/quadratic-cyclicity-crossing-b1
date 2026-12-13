"""Rational comparisons for right-witness.md. No numerical ODE solver."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Run without -O. These tests use assertions.")


def dyadic(exponent):
    exponent = Q(exponent)
    assert exponent.denominator == 1
    return Q(2)**int(exponent)


B = Q(17, 16)
p = 2*B - 1
R = (1+p)/p
h = dyadic(-128)
hp = dyadic(-128*p)
d = h**10
G = -(3*p-1)/(2*p*(2*p-1))
n = -32*dyadic(-64)
a1 = 1/p - n*G + hp
a = d*a1
v0 = d*n
mu = v0 - d*v0**2
m = -B*v0**2
assert (p, R, G) == (Q(9, 8), Q(17, 9), -Q(38, 45))
assert n == -dyadic(-59) and hp == dyadic(-144)
assert -m - B*v0**2 == 0 and 1 - 2*d*v0 > 0
assert max(abs(c) for c in (a, d, mu, m)) <= 2*d
assert abs(n) <= 1 and abs(a1) <= 2
assert abs(mu - d*n) <= d**3 and abs(m) <= B*d**2

# Implicit nullcline, reciprocal denominator and numerator at zero speed.
assert 4*abs(mu) + d*(9*d)**2 < 9*d and 18*d**2 < 1
ell_min = 1-18*d**2
assert 4*d**3 + d*(9*d)**2 <= 85*d**3
assert 4*abs(mu)/ell_min <= 9*d
assert (4*d**3 + 4*d*18*d**2)/ell_min <= 200*d**3
x = 3*d + 18*d**2
assert x < Q(1, 2) and 18*d**2 + x**2/(1-x) <= 50*d**2
assert 4*B + 2*B*9**2 + 2*(9+3*9) < 400
assert 400*d**2 < Q(1, 4)
assert 4*abs(m) + B*(9*d)**2 + 3*2*d*9*d < Q(3, 16)
# Taylor expansion (R2).
assert 6 + B*9 <= 17 and (2*3+2*B*4)*3 <= 45
num_err = (4*B + B*9**2 + 2*3*9)*d**2 + 2*B*3*85*d**3
assert num_err < 200*d**2
error = (3*(85+3*200)*d**3 + num_err/(1-x)
         + (17+45*d)*50*d**2 + 3*45*d**2)
assert error < 10**4*d**2
assert 2*3+6+p*4+2*3*2 <= 40 and 40+3*B*9 < 80
assert 3*(40+B*9) + 10**4*d < 300

# Drift and continuation over the right turn.
smin = h*dyadic(-64)
smax = h*dyadic(32)
assert smin == dyadic(-192) and smax == dyadic(-96)
assert 3/smin < dyadic(194)
assert 3 < 2**8 and dyadic(192*(p-1)) == dyadic(24)
drift = dyadic(68)*d
assert 196*2*300*d*dyadic(24) < drift < smin
assert R/(4*p) + drift < 2
assert (1-Q(3, 2)/R)/p > smax + drift
assert Q(5, 2)*(1-Q(5, 2)/R)/p + drift < 0
speed_err = dyadic(35)*dyadic(-640)
assert speed_err**2 >= 2*drift
err = 2*196*(10**4*d + 80*speed_err)/hp
assert err < dyadic(-400)
print("R3: normalized displacement error < 2^-400")
print("h = 2^-128, B = 17/16, k = 0, d = 2^-1280")

# Moment bounds. Square positive constants containing square roots.
assert (1-1/R)/p - 2*smax > Q(1, 4) and R/(2*p) < 1
assert Q(22, 7)**2*R/(2*p) < 16
assert R < 2 and p < 2 and 4/p <= 8
assert 2*(1-smax/R)/p > 1
assert 2*p+2+abs(G)+(p+2)*R <= 24
assert 2/p < 4 and p/2 < 1 and 2/(p-Q(1, 2))+4/p < 12
assert Q(22, 7)**2*(p*R/2) < 16 and 48*4/p <= 256
assert p/(p-Q(1, 2))-256*dyadic(-48) >= 1
assert 12*p+256*dyadic(-48) <= 16
assert (1-smax/R)/p > Q(1, 2)
assert 2*B/2/4 >= Q(1, 8) and 2*B*4/p <= 12
for exponent, sign in [(-64, 1), (0, -1), (32, 1)]:
    zp = dyadic(exponent*p)
    zq = dyadic(exponent*(p-Q(1, 2)))
    low = Q(1, 8)+zp/8-512*zq
    high = 8+12*zp-32*zq
    assert low <= high
    margin = low if sign > 0 else -high
    assert margin > Q(1, 10) > err
    print(f"  z = 2^{exponent}, sign {'+' if sign > 0 else '-'}, "
          f"first-order margin >= {margin}")

# Hausdorff distance in each direction.
assert 2*p*R/Q(3, 2) < 4 and 8/p < 3**2 and 2/p < 2**2
assert 4*dyadic(-48)+9*d/dyadic(-96)+3 < 7
assert 7*2*Q(3, 2)*Q(11, 7) < 50
print("Coefficient distance <= 2d, spherical Hausdorff estimate < 50*2^-48")
print("Rational inequalities passed. Analytic arguments are in right-witness.md.")
