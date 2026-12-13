# Two cycles in a rational quadratic field with \(B=17/16\)

This finite check uses the exact equation in Section 2 of the paper
and the moment comparison in Section 8. It supplies an example at a
fixed point on the saddle side. The upper bounds and the limit along
the whole interval are proved in the paper. The comparisons here
involve only rational numbers and square roots with elementary bounds.
The script [right_witness.py](right_witness.py) checks the constants.

## The field and the sign test

Use
\[
 \dot x=-y+B x^2+m y^2+a x,\qquad
 \dot y=x(1+y)+d x^2+\mu y^2
\]
with the following coefficients.
\[
 \begin{gathered}
 B=17/16,\qquad p=2B-1=9/8,\qquad R=(p+1)/p=17/9,\\
 h=2^{-128},\quad d=h^{10},\quad n=-32\sqrt h=-2^{-59},
 \quad G=-38/45,\qquad a_1=1/p-nG+h^p,\\
 a=d a_1,\qquad v_0=dn,\qquad
 \mu=v_0-dv_0^2,\qquad m=-Bv_0^2.
 \end{gathered}
\]
Thus \(k=0\) exactly, and the largest absolute coefficient change
from \(X_{17/16}\) is at most \(2d\). Take \(T=1\) and the same
displacement \(\Delta\) as in [witness.md](witness.md). Here the
minimum is \(s=hz\), with \(2^{-64}\le z\le 2^{32}\). We prove
\[
 \frac18+\frac{z^p}{8}-512 z^{p-1/2}-2^{-400}
 <\frac{\Delta(s)}{2d h^p}
 <8+12z^p-32 z^{p-1/2}+2^{-400}.                              \tag{R1}
\]
This has signs \(+,-,+\) at \(z=2^{-64},1,2^{32}\).
In this one field there are at least two distinct isolated cycles
within spherical Hausdorff distance \(50\cdot2^{-48}\) of
\(\Gamma_{17/16}\).

## 1. A uniform estimate on the real arcs

Write
\[
 \begin{aligned}
 F_0(t,w)&=t(1-t)+(1-B)w^2,\\
 \psi&=a_1t+t(1-t)+n[-p(1-t)^2+2t(1-t)],\\
 f&=w(\eta+w-t\eta')+
 \frac{t(1-t)-m(1-t)^2-B(w+\eta)^2+at(w+\eta)}{\ell-dw},
 \qquad \ell=1-2d\eta .
 \end{aligned}
\]
On \(0\le t\le3,\ |w|\le3\) we have
\[
 |f-F_0-dw(\psi-Bw^2)|\le10^4d^2,\qquad |f-F_0|\le300d .         \tag{R2}
\]
In fact \(|a_1|\le2,\ |n|\le1,\ |\eta|,|\eta'|\le9d\).
The bounds \(85d^3,200d^3\) for the errors in \(\eta,\eta'\)
from Section 1 of [witness.md](witness.md) still apply.
The numerator differs from
\(t(1-t)-Bw^2+d(a_1t-2Bn(1-t)^2)w\) by at most \(200d^2\).
The terms of orders zero and one before multiplication by \(d\)
are bounded by \(17,45\), respectively. The reciprocal denominator
has error at most \(50d^2\) relative to the expansion \(1+dw\).
These bounds and \(|\psi|\le40\) give (R2). The numerator at
\(w=0\) vanishes at \(0,1\), and its derivative differs from
\(1-2t\) by less than \(400d^2\). It has sign \(1-t\) on
\((0,3]\setminus\{1\}\), using also \(t(1-t)\ge3/16\) on
\([1/4,3/4]\).

Use the signed function
\[
 E^0(t)=E_p(t)-U(s)t^{1-p},\qquad
 E_p(t)=\frac{t}{p}(1-t/R),\qquad U(s)=s^{p-1}E_p(s).
\]
It solves \(dE^0/d\log t=t(1-t)+(1-p)E^0\), with \(E^0(s)=0\)
and \(|E^0-E_p|\le s\) on \([s,3]\).
For each actual arc
\[
 \frac{d}{d\log t}\big[t^{p-1}(E-E^0)\big]=t^{p-1}(f-F_0).
\]
Here \(2^{-192}\le s\le 2^{-96}\), \(\log(3/s)<194\),
\(t^{p-1}\le2,\ t^{1-p}\le2^{24}\). The total absolute length
in \(\log t\) up to the return to \(1\) is less than \(196\).
Consequently
\[
 |E-E^0|\le 2^{68} d,\qquad |w|<2 .
\]
As in Section 2 of [witness.md](witness.md), the estimate first
applies up to any exit. It rules out exit at \(|w|=3\), gives
positive energy on \([1,3/2]\) and excludes reaching \(5/2\).
The sign at \(w=0\) gives a nondegenerate turn
\(t_R\in(3/2,5/2)\) and return to \(1\).
No monotone arc can accumulate before a hit or turn, since its
invariant limit set would have \(w=f(t,0)=0\).
Thus the real displacement is analytic on the entire test interval.

As in the critical example, join the two negative arcs at \(1\)
with one-sided values and extend both absolute speeds by zero
from \(t_R\) to \(3\). Each differs from
\(u_s=\sqrt{2\max(E^0,0)}\) by at most \(2^{35}\sqrt d\),
since \(t^{p-1}E^0\) decreases for \(t>1\) and \(p>1\).
Integrating the weighted difference of \(f-F_0\) on the two
branches gives \(\Delta\), the jump in energy at \(1\).
Using (R2) and \(|\partial_w(w(\psi-Bw^2))|\le80\) gives
\[
 \left|\frac{\Delta(s)}{2d h^p}
 -\int_s^3 t^{p-2}(\psi-Bu_s^2)u_s\,\frac{dt}{h^p}\right|
 \le \frac{2\cdot196}{h^p}\big(10^4d+80\cdot2^{35}\sqrt d\big)
 <2^{-400}.                                                        \tag{R3}
\]

## 2. The three moments and the graph distance

For this \(p\) the Section 8 calculation gives
\[
 \int_s^3 t^{p-2}(\psi-Bu_s^2)u_s\,dt
 =h^p M_s+2B U(s) I_s-32\sqrt h\,J_s.
\]
We detail the smallness checks for the three moment bounds.
On \([1/2,1]\),
\(u_s^2\ge(1-1/R)/p-2s>1/4\).
On \([0,R]\), \(u_s\le\rho_B\le\sqrt{R/(2p)}<1\).
Together with \(\int_0^R\rho_B\,dt/t=\pi\sqrt{R/(2p)}<4\)
these give \(1/8\le M_s\le8,\ 1/4\le I_s\le4\).
The cancellation for \(J_s\) uses exactly
\(G=-(3p-1)/(2p(2p-1))\).
For \(0\le t\le s,\ \rho_B(t)\ge\sqrt t\).
The two integrals of \(\rho_B-u_s\) estimated in Section 8 give
\[
 \frac{p}{p-1/2}-256\sqrt s
 \le \frac{J_s}{s^{p-1/2}}\le12p+256\sqrt s .
\]
The outer bounds lie in \([1,16]\) since \(\sqrt s\le2^{-48}\).
Also \(s^p/2\le U(s)\le s^p/p\). This proves (R1) by (R3).
Opposite signs bracket isolated zeros since the displacement is
analytic and nonconstant. The single turn at the minimum
distinguishes the cycles.

Finally \(|E-E_p|<2s\). At the right turn
\(|t_R-R|\le 2s pR/t_R<4s\).
For equal \(t\) on the two graphs the difference of the absolute
speeds is at most \(2\sqrt s\). Over a missing interval of heights
at the right compare to the nearer turn, using
\(\rho_B^2\le2(R-t)/p\) below \(R\) and \(E_p\le0\) above \(R\).
At the left use \(\rho_B^2\le2s/p\) on \([0,s]\).
Including \(|\eta|\le9d\) gives Hausdorff distance at most
\(7\sqrt s\) in \((v,t)\), hence less than \(50\cdot2^{-48}\)
on the hemisphere as in Section 4 of [witness.md](witness.md).
