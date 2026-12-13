"""Exact arithmetic for the finite field in witness.md. No orbit integration."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise SystemExit("Run without -O. The comparisons are assertions.")


def exact_sqrt(value):
    from math import isqrt

    root = Q(isqrt(value.numerator), isqrt(value.denominator))
    assert root >= 0 and root**2 == value
    return root


h = Q(1, 10**12)
k, d = h**3, h**10
a1, n = 1 - Q(33, 5)*h**2, k - 7*h**2
v0 = d*n
a, mu = d*a1, v0 - d*v0**2
m = -k*(1 - 2*d*v0) - v0**2
assert abs(a1) <= 1 and abs(n) <= 1
assert max(abs(x) for x in (m, d, a, mu)) < 2*k
assert (-m - v0**2)/(1 - 2*d*v0) == k
assert k - n == 7*h**2 and abs(m + k) <= 3*d**2
assert abs(mu - d*n) <= d**3 and abs(mu) <= 2*d

# Bound the small root of eta = mu*(1-t)^2 + d*eta^2 and its derivative.
assert 4*abs(mu) + d*(9*d)**2 < 9*d and 18*d**2 < 1
assert 4*d**3 + d*(9*d)**2 <= 85*d**3
ell_min = 1 - 18*d**2
assert 4*abs(mu)/ell_min <= 9*d
assert (4*d**3 + 4*d*18*d**2)/ell_min <= 200*d**3
# The numerator at w=0 compared with t(1-t) and its derivative.
assert k + 3*d**2 >= abs(m)
assert 4*3 + 2*9**2 + (9 + 3*9) < 300
assert 4*k + 300*d**2 < Q(1, 4)
assert 4*abs(m) + (9*d)**2 + 3*d*(9*d) < Q(3, 16)
# W2. Uniform Taylor error in the rational expression for f.
num_err = (4*3 + 9**2 + 3*9)*d**2 + 2*3*85*d**3
assert num_err <= 130*d**2
x = 3*d + 18*d**2
assert x < Q(1, 2) and 18*d**2 + x**2/(1-x) <= 50*d**2
assert 6 + 4*k < 7 and 7 + 9 == 16 and (3 + 2*4)*3 == 33
assert 3 + 7 + 4 + 2*3*2 == 26
tay_err = (
    3*(85 + 3*200)*d**3 + num_err/(1-x)
    + (16 + 33*d)*50*d**2 + 3*33*d**2
)
assert tay_err < 10**4*d**2
assert 3*(26 + 9) + 10**4*d < 200 and 26 + 3*9 < 64

# Lengths in log t. Use positive Taylor partial sums of exp.
assert sum(Q(3**i, factorial(i)) for i in range(5)) > 10
assert sum(Q(2**i, factorial(i)) for i in range(3)) > 3
log_bound = 218
assert 2 + 3*36 <= log_bound and k == Q(1, 10**36)
assert Q(9, 2)/h + log_bound < 5/h
assert k + k*(5/h + 6 + Q(9, 2)) <= 6*h**2
drift = 2000*d/h
assert 200*d*(5/h + 2) <= drift and 4000 <= 64**2
err_energy = 6*h**2 + drift
assert Q(1, 2) + err_energy < 2
assert Q(3, 8) > err_energy and -Q(5, 8) + err_energy < 0

# W3 and inner estimate. t <= k in the inner segment.
model_error = 10/h**3*(10**4*d + 64**2*exact_sqrt(d/h))
assert (2*k + k**2 + k*(4*k + k**2))/h**2 <= 5*h
assert 2*k/h**2 + Q(173, 5)*k + 21*k**2 + 2*h*k <= 4*h
assert 5 < 3**2 and 9 + 5*h < 4**2
inner_error = 600*exact_sqrt(h)
assert 9*(9*h*4 + 7*3*exact_sqrt(h)) <= inner_error
# Outer segment with signed conservative energy.
assert (2*k + k**2 + 2*k*(log_bound + 6 + Q(9, 2)))/h**2 <= 500*h
assert 9 + 500*h < 4**2 and 500 + 12 <= 512
assert 7 + Q(173, 5)*3 + 21*9 + 9 <= 320
outer_error = 1100000*h
assert 2*log_bound*(512*h*2 + 320*4*h) <= outer_error
assert 2*320*2*Q(3, 2) < 2000
assert 2*(7 - Q(173, 10) + Q(21, 2)) == Q(2, 5)
total_error = model_error + inner_error + outer_error + 2000*exact_sqrt(k)
assert total_error < Q(1, 1000)
print("W1: normalized displacement error < 1/1000")
print("h = 10^-12, B = 1, k = 10^-36, d = 10^-120")
for v, sign in [(Q(1, 4), 1), (Q(1), -1), (Q(2), 1), (Q(12, 5), -1)]:
    # Affine in pi. Check both endpoints of the classical enclosure.
    def profile(pi):
        return (Q(2, 5) - 2*v**2)*pi + Q(14, 3)*v**3 - Q(2, 5)*v**5

    margin = min(sign*profile(pi) for pi in (Q(3), Q(22, 7)))
    assert margin > Q(1, 2) > total_error
    print(f"  z = {str(v**2/2):>4}, sign {'+' if sign > 0 else '-'}, "
          f"limiting margin >= {margin}")

# Turns and both sides of the Hausdorff comparison in witness.md.
assert Q(4, 3)*err_energy < 10*h**2
assert Q(7, 2)**2 > 12
assert Q(7, 2)*h + 64*exact_sqrt(d/h) + 9*d < 4*h
assert 20*h**2 + 9*d < h
assert 20 < 5**2 and 2*k < h**2
assert 7*2*Q(3, 2)*Q(11, 7) < 50
print("Coefficient distance < 2k, spherical Hausdorff estimate < 50h")
print("Rational inequalities passed. Analytic arguments are in witness.md.")
