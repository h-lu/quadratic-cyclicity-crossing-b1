"""Generate the disk views and both numbered figures from their formulas.

Run from the paper directory. Figure 1 uses cubic Hermite interpolation
on 64 subintervals, evaluating the functions and slopes in double
precision. Figure 2 uses bracketed zeros of a limiting function and
two exact parabolic arcs. No ODE integration is used.
"""
from math import atan, atanh, cos, exp, log1p, pi, sin, sqrt
from pathlib import Path

output = Path("build/transition.tex")
output.parent.mkdir(exist_ok=True)

blue = "blue!80!teal"
orange = "orange!92!black"
gray = "black!45"
commands = [
    r"\begin{tikzpicture}[font=\footnotesize, line cap=round,line join=round]"
]


def fmt(x, y):
    return f"({x:.6f},{y:.6f})"


def draw(geometry, style="black!65,thin"):
    commands.append(fr"\draw[{style}] {geometry};")


def text(x, y, label, style=""):
    commands.append(fr"\node[{style}] at {fmt(x, y)} {{" + label + "};")


def segment(start, end, style="black!65,thin"):
    draw(fmt(*start) + " -- " + fmt(*end), style)


def profile(x0, x1, y0, y1, fun, deriv, y4_bound):
    width, height = 4.42, 3.38
    sx, sy = width/(x1-x0), height/(y1-y0)

    def point(x, y):
        return (x-x0)*sx, (y-y0)*sy

    # Hermite remainder bound in cm, well below a stroke width.
    step = (x1-x0)/64
    assert sy*y4_bound*step**4/384 < 0.00001
    path = [fmt(*point(x0, fun(x0)))]
    for n in range(64):
        a, b = x0 + step*n, x0 + step*(n+1)
        path.append(" .. controls " + fmt(*point(a+step/3, fun(a)+deriv(a)*step/3)))
        path.append(" and " + fmt(*point(b-step/3, fun(b)-deriv(b)*step/3)))
        path.append(" .. " + fmt(*point(b, fun(b))))
        assert y0 <= fun(a) <= y1 and y0 <= fun(b) <= y1
    draw("\n".join(path), f"{blue},line width=1.1pt")
    return point


def dot(x, y):
    commands.append(
        fr"\filldraw[fill={orange},draw=black,line width=.45pt] "
        + fmt(x, y) + " circle[radius=2.15pt];"
    )


def ytick(y, label):
    segment((-0.065, y), (0, y))
    text(-0.03, y, label, "anchor=east,inner sep=2pt")


def xtick(x, label):
    segment((x, -0.065), (x, 0))
    text(x, -0.035, label, "anchor=north,inner sep=2pt")


bc = (3/(2*pi))**(2/3)
x0, x1 = 0.32, 1.25
segment((0, 0), (0, 3.38))
segment((0, 0), (4.42, 0))
level = 3.38*4*pi/36
segment((0, level), (4.42, level), f"{gray},densely dashed")
p = profile(x0, x1, 0, 36, lambda b: 6*b**(-1.5), lambda b: -9*b**(-2.5),
            6*1.5*2.5*3.5*4.5*x0**(-5.5))
xb, yb = p(bc, 4*pi)
segment((xb, 0), (xb, yb), f"{gray},densely dashed")
dot(xb, yb)
for b, label in [(0.4, "$0.4$"), (bc, r"$b_{\mathrm c}$"), (0.9, "$0.9$"),
                 (1.2, "$1.2$")]:
    xtick(p(b, 0)[0], label)
for y, label in [(0, "$0$"), (4*pi, r"$4\pi$"), (30, "$30$")]:
    ytick(p(0, y)[1], label)
text(2.21, 3.77, r"\textup{(a)}\enspace $6/b^{3/2}$")
text(4.68, 0, "$b$")

commands.append(r"\begin{scope}[xshift=5.93cm]")


def f(v):
    return 2*pi/5 - 2*pi*v**2 + 14*v**3/3 - 2*v**5/5


def df(v):
    return -4*pi*v + 14*v**2 - 2*v**4


segment((0, 0), (0, 3.38))
segment((0, 0), (4.42, 0))
zero = 3.38*2.55/4
segment((0, zero), (4.42, zero), "black!65,thin")
p = profile(0, 2.4, -2.55, 1.45, f, df, 48*2.4)
for v, sign, label in [(0.25, 1, "$1/4$"), (1, -1, "$1$"), (2, 1, "$2$"),
                       (2.4, -1, "$12/5$")]:
    assert sign*f(v) > 0.5
    x, y = p(v, f(v))
    segment((x, zero), (x, y), f"{gray},densely dashed")
    dot(x, y)
    xtick(x, label)
for y in [-2, -1, 0, 1]:
    ytick(p(0, y)[1], f"${y}$")
text(2.21, 3.77, r"\textup{(b)}\enspace $2\pi/5+F_{0,7}(v^2/2)$")
text(4.9, 0, "$v$")
commands.extend([r"\end{scope}", r"\end{tikzpicture}"])
output.write_text("\n".join(commands)+"\n")
print("Wrote", output, "from the two analytic functions.")

# Figure 2(a). Substitute u = v*t in the rational kernel. Here we return
# integrals of t^j*(1-t^2)/(1-x*t^2) for j = 0 and 2.
def kernel(x):
    if abs(x) <= 0.25:
        # The geometric-series tail is at most 0.25^32/(1-0.25).
        def moment(j):
            return sum(2*x**i/((2*i+j+1)*(2*i+j+3)) for i in range(32))

        return moment(0), moment(2)
    if x >= 1:
        assert x < 1+1e-14
        return 1.0, 1/3
    q = sqrt(abs(x))
    a0 = (atanh(q) if x > 0 else atan(q))/q
    a2 = (a0-1)/x
    return (1+(x-1)*a0)/x, (1/3+(x-1)*a2)/x


def displacement(b, v):
    m0, m2 = kernel(b*v**2)
    return 2*pi/5-2*pi*v**2 + v**3*(7*m0-3*v**2*m2)


def zero(b, branch):
    top = min(3.0, 1/sqrt(b)) if b > 0 else 3.0
    tests = (0.25, 1, sqrt(3), top)
    lo, hi = tests[branch:branch+2]
    sign = -1 if branch == 1 else 1
    assert sign*displacement(b, lo) > 0 > sign*displacement(b, hi)
    for _ in range(55):
        mid = (lo+hi)/2
        if sign*displacement(b, mid) > 0:
            lo = mid
        else:
            hi = mid
    v = (lo+hi)/2
    assert abs(displacement(b, v)) < 2e-12, (b,v,branch,b*v**2,displacement(b,v))
    z = -log1p(-b*v**2)/(2*b) if b else v**2/2
    return exp(-z/2)


# The strict enclosure for b_dagger is checked in transition_bounds.py.
b_end = 0.24855823165339908
v_end = 1/sqrt(b_end)
assert abs(2*pi/5 - 2*pi*v_end**2 + 7*v_end**3 - v_end**5) < 1e-12
lo_b, hi_b = -1/32, 3/10
width, height = 4.52, 3.38


def branch_point(b, y):
    return width*(b-lo_b)/(hi_b-lo_b), height*y


output = Path("build/loss.tex")
commands[:] = [commands[0]]
segment((0, 0), (0, height))
segment((0, 0), (width, 0))
for y, label in [(0, "$0$"), (0.5, r"$1/2$"), (1, "$1$")]:
    ytick(height*y, label)
for b, label in [(0, "$0$"), (0.1, "$0.1$"), (b_end, r"$b_\dagger$"),
                 (hi_b, "$0.3$")]:
    xtick(branch_point(b, 0)[0], label)
segment(branch_point(0, 0), branch_point(0, 1), "black!45,densely dotted")
text(2.26, 3.77, r"\textup{(a)}\enspace $e^{-z/2}$")
text(4.85, 0, "$b$")

for branch in range(3):
    stop = hi_b if branch < 2 else b_end
    points = []
    prev = None
    for i in range(65):
        b = lo_b+(stop-lo_b)*i/64
        y = 0 if (branch == 2 and i == 64) else zero(b, branch)
        if prev is not None:
            old_b, old_y = prev
            # Midpoint check at the final drawing size, in cm.
            assert height*abs(zero((old_b+b)/2, branch)-(old_y+y)/2) < 0.002
        points.append(fmt(*branch_point(b, y)))
        prev = b, y
    style = "orange!70!red,densely dashed" if branch == 1 else blue
    draw(" --\n".join(points), f"{style},line width=1.05pt")
commands.append(r"\filldraw[fill=white,draw=black,line width=.62pt] "
                + fmt(*branch_point(b_end, 0)) + " circle[radius=2.1pt];")

# Figure 2(b). W = w/w0, q = t/w0^2. The derivative dq/dW = W
# determines both control points of every parabolic arc exactly.
commands.append(r"\begin{scope}[xshift=5.98cm,>=stealth]")
segment((0, 0), (0, height))
segment((0, 0), (width, 0))


def saddle_point(w, q):
    return width*(w+2.35)/4.6, height*q/1.5


def parabola_piece(a, b, arrow=False):
    f0, f1 = (a*a-1)/2, (b*b-1)/2
    delta = (b-a)/3
    path = (fmt(*saddle_point(a, f0))
            + " .. controls " + fmt(*saddle_point(a+delta, f0+a*delta))
            + " and " + fmt(*saddle_point(b-delta, f1-b*delta))
            + " .. " + fmt(*saddle_point(b, f1)))
    draw(path, f"{blue},line width=1.1pt"+(",->" if arrow else ""))


parabola_piece(-2, -1.52, True)
parabola_piece(-1.52, -1)
parabola_piece(1, 1.62, True)
parabola_piece(1.62, 2)
segment(saddle_point(-1, 0), saddle_point(0.3, 0), "black,line width=1.15pt,->")
segment(saddle_point(0.3, 0), saddle_point(1, 0), "black,line width=1.15pt")
for w in (-1, 1):
    commands.append(r"\fill " + fmt(*saddle_point(w, 0)) + " circle[radius=2.1pt];")
for w in [-2, -1, 0, 1, 2]:
    xtick(saddle_point(w, 0)[0], "$"+str(w)+"$")
for q, label in [(0.5, "$1/2$"), (1, "$1$"), (1.5, "$3/2$")]:
    ytick(saddle_point(0, q)[1], label)
text(2.26, 3.77, r"\textup{(b)}\enspace $t/w_0^2$")
text(5.09, 0, "$w/w_0$")
commands.extend([r"\end{scope}", r"\end{tikzpicture}"])
output.write_text("\n".join(commands)+"\n")
print("Wrote", output, "from the limiting zeros and the two parabolic arcs.")

# The introductory disks show (1.2) on the upper hemisphere, projected
# stereographically from its south pole. For x = tan(a), multiply the
# homogeneous coordinates (x, y, 1) by cos(a)**2 before projecting.
output = Path("build/graphics.tex")
commands[:] = [commands[0]]
examples = [
    (3/4, r"$1/2<B_0<1$", r"$I_{6b}^1$", "Elliptic point"),
    (1, r"$B_0=1$", r"$DI_{2b}$", "Line of equilibria"),
    (11/10, r"$B_0>1$", r"$I_{14}^1$", "Saddle point"),
]
for i, (base, interval, name, kind) in enumerate(examples):
    commands.append(fr"\begin{{scope}}[xshift={4.75*i}cm]")
    rim = "orange!70!red,line width=1pt" if base == 1 else "black!60,thin"
    draw("(0,0) circle[radius=1.06cm]", rim)
    arc = []
    for j in range(193):
        angle = pi*(j/192-0.5)
        c, s = cos(angle), sin(angle)
        X, Y, Z = s*c, ((2*base-1)*s*s-c*c/base)/2, c*c
        scale = 1/(Z+sqrt(X*X+Y*Y+Z*Z))
        x, y = scale*X, scale*Y
        if j in (0, 192):
            assert abs(x)+abs(y-1) < 1e-14
            x, y = 0, 1
        else:
            assert x*x+y*y < 1
        arc.append(fmt(1.06*x, 1.06*y))
    draw(" --\n".join(arc), f"{blue},line width=1pt")
    commands.append(r"\fill (0,1.06) circle[radius=1.7pt];")
    text(0, 1.42, interval)
    text(0, -1.43, name+r"\enspace "+kind)
    commands.append(r"\end{scope}")
commands.append(r"\end{tikzpicture}")
output.write_text("\n".join(commands)+"\n")
print("Wrote", output, "from the marked parabolas.")
