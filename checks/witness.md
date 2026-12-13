# One rational quadratic field at the transition

Here is a finite lower-bound check independent of the asymptotic error
notation in the paper. It uses the chart and the exact differential
equation in Section 2. The four signs concern the full displacement on
the same section, in the same field. The script [witness.py](witness.py)
checks the rational bounds below, including the final signs. No orbit
integration or floating-point evaluation of an exponential is needed.

## Coefficients and conclusion

Use the field
\[
 \dot x=-y+x^2+m y^2+a x,\qquad
 \dot y=x(1+y)+d x^2+\mu y^2.
\]
All coefficients are given by the following rational expressions.
\[
 \begin{gathered}
 h=10^{-12},\quad k=h^3,\quad d=h^{10},\qquad
 a_1=1-33h^2/5,\quad n=k-7h^2,\\
 a=d a_1,\qquad v_0=dn,\qquad
 \mu=v_0-dv_0^2,\qquad m=-k(1-2d v_0)-v_0^2 .
 \end{gathered}
\]
In particular \(v_0-d v_0^2=\mu\) and the paper's parameter \(k\)
is exactly \(h^3\). The coefficient distance to \(X_1\) in maximum
norm is less than \(2k\). This field has at least three distinct isolated
cycles at Hausdorff distance less than \(50h\) from \(\Gamma_1\). This
particular numerical radius is a bound for the constructed cycles.
The upper-bound neighborhoods in the paper are existential.

Set \(z=V^2/2\) and \(s=k\exp(-z/h)\) for \(1/4\le V\le3\).
We use the section \(T=1\). The increasing branch from the minimum
\(s\) passes through the maximum and returns to \(1\). Subtract from
its energy there the energy of the negative branch from \(s\) traced
backwards to \(1\). Call this difference \(\Delta(s)\). We prove
\[
 \left|\frac{\Delta(s)}{d h^2}
  -\left(\frac{2\pi}{5}-2\pi V^2+\frac{14}{3}V^3-\frac25 V^5\right)
 \right|<10^{-3}.                                                   \tag{W1}
\]
The polynomial in parentheses has signs \(+,-,+,-\) at
\(V=1/4,1,2,12/5\), with absolute values greater than \(1/2\),
using \(3<\pi<22/7\). Thus one analytic displacement has at least
three isolated zeros with a unique left turn on each resulting orbit.

## 1. Equation on the two branches

Use the paper's \(t,v,w,\eta,E\) and \(u=|w|\).
Set
\[
 A_k=t(1-t)+k(1-t)^2,\qquad
 \psi=a_1t+A_k+n(-1+4t-3t^2).
\]
On \(0\le t\le3,\ |w|\le3\), with \(\ell=1-2d\eta\), the exact
energy equation off the turns is
\[
 f=\frac{dE}{d\log t}
 =w(\eta+w-t\eta')+
   \frac{t(1-t)-m(1-t)^2-(w+\eta)^2+at(w+\eta)}{\ell-dw}.
\]
We use the bounds
\[
 |f-A_k-dw(\psi-w^2)|\le10^4 d^2,\qquad |f-A_k|\le200d .           \tag{W2}
\]
For details, \(|a_1|,|n|\le1\), \(|m+k|\le3d^2\) and
\(|\mu-dn|\le d^3\). The map \(\eta\mapsto\mu(1-t)^2+d\eta^2\)
is a contraction on \([-9d,9d]\) into itself. It gives
\[
 |\eta-dn(1-t)^2|\le85d^3,\quad |\eta'|\le9d,\quad
 |\eta'+2dn(1-t)|\le200d^3 .
\]
For the derivatives use \(\ell\eta'=-2\mu(1-t)\).
The numerator in the fraction in \(f\) differs from
\(A_k-w^2+d(a_1t-2n(1-t)^2)w\) by at most \(130d^2\).
The reciprocal of its denominator differs from \(1+dw\)
by at most \(50d^2\), by the geometric identity for \(1/(1-x)\)
with \(x=dw+2d\eta\). Now \(|A_k-w^2|\le16\),
\(|(a_1t-2n(1-t)^2)w|\le33\), and \(|\psi|\le26\).
Multiplication gives (W2). When \(w=0\), the numerator has
derivative differing from \(1-2t\) by at most \(4k+300d^2\)
and vanishes at \(1\). It equals \(k\ell(0)>0\) at \(0\).
Using the derivative on \([0,1/4]\) and \([3/4,3]\), and
\(t(1-t)\ge3/16\) on \([1/4,3/4]\), its sign is the sign of
\(1-t\) away from \(1\).

## 2. The actual return and an integral bound

Use
\[
 U_s=t-t^2/2-s+s^2/2+
      k[\log(t/s)-2(t-s)+(t^2-s^2)/2],\qquad
 u_0=\sqrt{2\max(U_s,0)} .
\]
Then \(dU_s/d\log t=A_k\). We have \(\log(3/k)<218\)
by \(e^3>10,\ e^2>3\), so \(\log(3/s)<5/h\). Throughout
\([s,3]\),
\[
 |U_s-(t-t^2/2)|\le6h^2 .
\]
Along either branch from \(s\) and along the continuation over
the right turn back to \(1\), integration of (W2) gives
\[
 |E-U_s|\le 2000d/h,\qquad |w|<2 .
\]
Indeed the total absolute length in \(\log t\) on either path is
at most \(5/h+2\), and the energy bound excludes reaching
\(|w|=3\). The sign of \(f(t,0)\) excludes a second turn up to
\(1\). The energy is positive on \([1,3/2]\) and cannot reach
\(t=5/2\). On \([3/2,5/2]\) the acceleration at zero speed is
strictly negative. Hence there is a nondegenerate turn
\(t_R\in(3/2,5/2)\) and the returning branch reaches \(1\).
An indefinitely monotone arc in this compact strip for fixed \(s\)
would have an invariant limit set with constant \(t\), which
requires \(w=f(t,0)=0\). The only candidate \(t=1\) is excluded
by the energy bound. The turn at \(s\) is transverse to \(w=0\)
and both hits at \(1\) are regular, so \(\Delta\) is analytic.

Use the positive speed on the full increasing path and the absolute
negative speed, joined at \(1\) with its two one-sided values.
Extend both speeds by zero beyond \(t_R\) to \(3\). Each differs
from \(u_0\) by at most \(64\sqrt{d/h}\), also in the extensions
since \(U_s\) decreases for \(t>1\).
Integration of \(f_+-f_-\) in increasing \(t\) gives precisely
\(\Delta\). The \(A_k\) terms cancel and
\(|\partial_u(u(\psi-u^2))|\le64\). Therefore
\[
 \left|\frac{\Delta}{d h^2}
   -2\int_s^3\frac{\psi-u_0^2}{h^2}u_0\frac{dt}{t}\right|
 \le \frac{10}{h^3}\left(10^4d+64^2\sqrt{d/h}\right).             \tag{W3}
\]

## 3. Two elementary integral comparisons

The exact identity
\[
 \psi=t(2-t)+h^2 C(t)+k(2t-2t^2),\qquad
 C(t)=7-\frac{173}{5}t+21t^2
\]
simplifies both comparisons.

On \([s,k]\) put \(y=h\log(t/s)\), so \(0\le y\le z\).
The formula for \(U_s\) gives
\[
 |u_0^2/h^2-2y|\le5h,\qquad |\psi/h^2-7|\le4h,\qquad
 |u_0/h-\sqrt{2y}|\le3\sqrt h,\qquad u_0/h\le4 .
\]
Thus the inner contribution to the integral including the factor
2 in (W3) differs from
\(2\int_0^z(7-2y)\sqrt{2y}\,dy=14V^3/3-2V^5/5\)
by at most \(600\sqrt h\).

On \([k,3]\) let \(\rho=\sqrt{\max(t(2-t),0)}\).
Since \(u_0(u_0^2-2U_s)=0\), we can use the signed \(2U_s\)
in the factor \(\psi-u_0^2\). From
\(\log(t/s)=z/h+\log(t/k)\) we obtain
\[
 |(2U_s-t(2-t))/h^2-2z|\le500h,\qquad
 |(\psi-2U_s)/h^2-C(t)+2z|\le512h,\qquad |u_0-\rho|\le4h .
\]
Use \(|C(t)-2z|\le320,\ u_0\le2,\ \log(3/k)<218\).
The error relative to \(2\int_k^3(C(t)-2z)\rho\,dt/t\) is
at most \(1100000h\). Extending the integral down to zero
costs at most \(2000\sqrt k\), since \(\rho\le\sqrt{2t}\).
The extended integral equals \(2\pi/5-4\pi z\), by
\(\int_0^2\rho\,dt/t=\pi\) and
\(\int_0^2\rho\,dt=\int_0^2 t\rho\,dt=\pi/2\).
Adding the errors to (W3) proves (W1).

## 4. Distance to the entire marking

On either branch \(\big||w|-\rho\big|\le
\sqrt{12}\,h+64\sqrt{d/h}\) by the energy bounds. At the right
turn, \(|t_R-2|\le10h^2\) since \(t_R>3/2\).
Also \(s\le h^3\). For a common height compare corresponding
signs of \(v=\eta+w\) and the two values \(\pm\rho\) on the
parabola. Where the heights do not overlap compare to the
corresponding turn, using \(\rho^2=t(2-t)\) on \([0,2]\).
This gives distance at most \(7h\) in \((v,t)\) in both directions,
including \(t=0\). The inverse map normalizes
\((-v,1-t,t)\), whose norm is at least \(1/\sqrt2\).
Euclidean chord distance after normalization is at most
\(2\sqrt2\) times the coordinate distance, and spherical distance
is at most \(\pi/2\) times chord distance. This proves the claimed
Hausdorff bound for all three cycles.
