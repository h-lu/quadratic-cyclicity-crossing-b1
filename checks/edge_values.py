"""Small numerical cross-check of the scalar integral, not a proof.

Compute the same curve by two formulas. One uses the beta and Gauss
hypergeometric functions and the quadratic antiderivative. The other
uses a desingularized real quadrature and solves for a1 directly.
"""
from mpmath import mp


def geometry(h, b):
    k = h**3
    e = h*b
    B = 1+e
    p = 1+2*e
    w = mp.sqrt(k/e)
    L = 2*(1-2*k)/p
    N = (1-k)/B
    endpoint = (L+mp.sqrt(L**2+4*N*w**2))/(2*N)
    return k, e, B, p, w, L, N, endpoint


def beta_evaluation(h, b):
    k, e, B, p, w, L, N, top = geometry(h, b)
    n1 = (k-3*B*w*w)/p
    # sqrt(S(t)) = w*sqrt((1-t/top)*(1+N*top*t/w^2)).
    def moment(index):
        power = 2*e+index
        hyp = mp.hyp2f1(-mp.mpf("0.5"), power, power+mp.mpf("1.5"),
                       -N*top**2/w**2)
        return w*top**power*mp.beta(power, mp.mpf("1.5"))*hyp

    q = ((p+2)*n1*moment(2)-2*B*w**2*moment(0))/moment(1)
    inv0 = (mp.pi-mp.atan(2*mp.sqrt(N)*w/L))/mp.sqrt(N)
    inv1 = (L*inv0/2+w)/N
    integral = (q-2*B*L)*inv0 + (2*B*N-(p+2)*n1)*inv1
    return 6*B*w/e+2*integral


def direct_evaluation(h, b):
    k, e, B, p, w, L, N, top = geometry(h, b)
    n1 = (k-3*B*w*w)/p
    # Use t=top*(1-x^2). This removes the moving right-turn singularity.
    # Integrate off the constant term at zero before evaluating the moment.
    def t(x):
        return top*(1-x**2)

    def speed_over_x(x):
        return mp.sqrt(N*top*t(x)+w*w)

    def speed(x):
        return x*speed_over_x(x)

    def psi_without_a_or_constant(y):
        return ((1-y) + k*(y-2) + n1*(p*(2-y)+2*(1-y)))

    def first(y):
        return psi_without_a_or_constant(y)-B*(L-N*y)

    knots = [0, mp.mpf("0.5"), 1-h, 1-h*h, 1]

    def moment_remainder(x):
        y = t(x)
        # (sqrt(S)-w)/t = (L-Nt)/(sqrt(S)+w).
        regular = 2*B*w*w*(L-N*y)/(speed(x)+w)+first(y)*speed(x)
        return y**(2*e)*regular*2*top*x

    def moment_slope(x):
        return t(x)**(2*e)*speed(x)*2*top*x

    moment = 2*B*w**3*top**(2*e)/(2*e) + mp.quad(moment_remainder, knots)
    a1 = -moment/mp.quad(moment_slope, knots)

    def outer(x):
        y = t(x)
        numerator = a1 + psi_without_a_or_constant(y) - 3*B*(L-N*y)
        return 2*top*numerator/speed_over_x(x)

    # The entrance term at chi=3B is the integral of 6B v' in scaled time.
    return 6*B*w/e + 2*mp.quad(outer, knots)


def root_at(h):
    bc = (3/(2*mp.pi))**(mp.mpf(2)/3)
    slope = 17*bc**2/9
    return mp.findroot(lambda b: beta_evaluation(h, b),
                       (bc, bc+2*slope*h), tol=mp.eps*100)


def run():
    # This calculation intentionally uses only three fixed values of h.
    with mp.workdps(50):
        bc = (3/(2*mp.pi))**(mp.mpf(2)/3)
        slope = 17*bc**2/9
        print("Numerical diagnostics only")
        print("bc =", mp.nstr(bc, 18), " 17*bc^2/9 =", mp.nstr(slope, 18))
        print("h       b*(h)                (b*(h)-bc)/h     sign at bc")
        for power in (2, 3, 4):
            h = mp.mpf(10)**(-power)
            root = root_at(h)
            with mp.workdps(32):
                repeat = root_at(h)
            direct = direct_evaluation(h, root)
            check_h = beta_evaluation(h, bc)
            comparison = direct_evaluation(h, bc)
            if max(abs(direct), abs(check_h-comparison), abs(repeat-root)) > mp.mpf("1e-26"):
                raise ArithmeticError("The quadratures or root precisions disagree.")
            if not (mp.mpf("0.60") < root < mp.mpf("0.64") and check_h > 0):
                raise ArithmeticError("Unexpected local value.")
            print(f"1e-{power}   {mp.nstr(root, 18):<21} {mp.nstr((root-bc)/h, 13):<17} +")
        print("Two evaluations and a precision change agree to absolute 1e-26.")


if __name__ == "__main__":
    run()
