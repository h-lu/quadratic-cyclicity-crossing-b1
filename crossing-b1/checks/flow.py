"""Independent numerical shooting in (t,v). No first variation or fitted return.

Multiply (2.1) by t and use the resulting polynomial vector field. Compare
the two large-t extrema from the same small-t turn, or from opposite saddles.
Finite precision and truncation make this a diagnostic only.
"""
from decimal import Decimal as D, localcontext

if not __debug__:
    raise SystemExit("Run without -O. The diagnostics use assertions.")


def product_at(x, y, n):
    """Coefficient of degree n of a product of two truncated series."""
    return sum(x[i] * y[n-i] for i in range(n+1))


def evaluate(series, x):
    value = series[-1]
    for c in reversed(series[:-1]):
        value = value*x + c
    return value


class Field:
    def __init__(self, h, b):
        self.h = h
        self.b = b
        self.B = 1 + b*h
        p = 2*self.B - 1
        self.k = h**3
        self.d = h**10
        self.a = self.d * (1/p - 33*h*h/5)
        root = self.d * (self.k - 7*h*h)/p
        self.m = -self.k * (1 - 2*self.d*root) - self.B*root**2
        self.mu = root - self.d*root**2

    def q(self, t, v):
        return v - self.d*v*v - self.mu*(1-t)**2

    def turn(self, s):
        rhs = self.mu * (1-s)**2
        return 2*rhs / (1+(1-4*self.d*rhs).sqrt())

    def saddle(self, sign):
        # At t=0, v'=v*q(0,v)-B*v^2-m.  The other eigenvalue is q.
        v = sign * self.h/self.b.sqrt()
        for _ in range(9):
            value = (1-self.B)*v*v - self.d*v**3 - self.mu*v - self.m
            deriv = 2*(1-self.B)*v - 3*self.d*v*v - self.mu
            v -= value/deriv
        normal = self.q(0, v)
        deriv = 2*(1-self.B)*v - 3*self.d*v*v - self.mu
        assert normal*sign > 0 and deriv*sign < 0
        # v(t)=v(0)+slope*t+... on the transverse separatrix.
        slope = (1 + 2*self.m + (2*self.mu+self.a)*v)/(normal-deriv)
        return v, slope, -deriv/normal

    def step(self, t, v, step, degree):
        # In the compactified time, t'=t*q and
        # v'=v*q+t*(1-t)-m*(1-t)^2-B*v^2+a*t*v.
        ts, vs, qs = [t], [v], []
        for i in range(degree):
            vv = product_at(vs, vs, i)
            tt = product_at(ts, ts, i)
            one_minus_sq = (i == 0) - 2*ts[i] + tt
            qs.append(vs[i] - self.d*vv - self.mu*one_minus_sq)
            ft = product_at(ts, qs, i)
            fv = (product_at(vs, qs, i) + ts[i] - tt - self.m*one_minus_sq
                  - self.B*vv + self.a*product_at(ts, vs, i))
            ts.append(ft*step/(i+1))
            vs.append(fv*step/(i+1))
        return ts, vs

    def right_turn(self, sign, s, cutoff, step_size, degree):
        if s is None:
            root, slope, _ = self.saddle(sign)
            t, v = cutoff, root + slope*cutoff
        else:
            t, v = s, self.turn(s)
        for _ in range(30000):
            # Local time unit from t, v and the force k near a small turn.
            step = sign * step_size / ((t+self.k).sqrt()+abs(v))
            ts, vs = self.step(t, v, step, degree)
            t_new, v_new = sum(ts), sum(vs)
            if sign*self.q(t_new, v_new) <= 0:
                assert t > D("1.5")
                left, right = D(0), D(1)
                for _ in range(200):
                    mid = (left+right)/2
                    if sign*self.q(evaluate(ts, mid), evaluate(vs, mid)) > 0:
                        left = mid
                    else:
                        right = mid
                return evaluate(ts, (left+right)/2)
            assert t < t_new < 3 and abs(v_new) < 2
            t, v = t_new, v_new
        raise ArithmeticError("The large-t turn was not reached")

    def split(self, z, cutoff, step_size, degree):
        s = None if z is None else self.k*(-z/self.h).exp()
        plus, minus = (self.right_turn(sign, s, cutoff, step_size, degree)
                       for sign in (1, -1))
        return (plus-minus)/(self.d*self.h**2)


def run(precision, cutoff, step_size, degree):
    values = {}
    with localcontext() as context:
        context.prec = precision
        for b in ("0.20", "0.25", "0.255", "0.26"):
            field = Field(D("0.005"), D(b))
            if b == "0.20":
                # Same coefficients and opposite time directions for all four turns.
                for z in ("0.02", "0.6", "2.4", "6"):
                    values[f"b={b}, z={z}"] = field.split(
                        D(z), D(cutoff), D(step_size), degree)
            values[f"b={b}, separatrices"] = field.split(
                None, D(cutoff), D(step_size), degree)
            gap = field.saddle(1)[2] - field.saddle(-1)[2]
            assert gap > 0
            values[f"b={b}, exponent gap / (d h)"] = gap/(field.d*field.h)
    return values


if __name__ == "__main__":
    coarse = run(54, "1e-23", "0.55", 40)
    fine = run(68, "1e-30", "0.41", 50)
    print("Numerical shooting only, h=0.005. Splits are (t_R+ - t_R-)/(d h^2).")
    assert max(abs(fine[key]-coarse[key]) for key in fine) < D("1e-12")
    for key, value in fine.items():
        print(f"  {key}: {value:+.10f}")
    signs = [v > 0 for k, v in fine.items() if "z=" in k]
    assert signs == [True, False, True, False]
    assert fine["b=0.255, separatrices"] < 0 < fine["b=0.26, separatrices"]
    print("Two discretizations agree within 1e-12. No rigorous ODE error bound.")
