# Checking the two differentiations at a turn

This is an expanded calculation for Proposition 7 of the
[paper](../sections/derivatives.tex). Start from the bounds of Lemmas
8 and 9 for a single branch. The two cuts may be different.
Hold the numerical cut $l=\delta V^2$ fixed when taking derivatives.
Write
$$
 L=l/s,\quad m=M_*/V^2,\quad \omega=\omega_*,\quad
 N=N_1,\quad Q=N_X/M,\quad H=M_X/M.
$$
Use $\gamma=1/40$.

## Moving terms and their signs

For a function $g(t,E)$ put $p_g=tg_t+N g_E$. With
$\tau=\log(t/s)$ held fixed, the derivative in $X=\log(T/s)$
is $-p_g$. Differentiating again gives
$$
 q_g=tg_t+t^2g_{tt}+2tN g_{tE}+N^2g_{EE}+N_2g_E,
 \qquad N_2=s\partial_s[N(se^\tau,s)] .
$$
At fixed $t$, the derivative of $p_g$ in $X$ is
$B_g=M(tg_{tE}+N g_{EE}+Q g_E)$ and the derivative of
$M g_E$ is $C_g=M^2g_{EE}+MHg_E$.
In the following identities every integrand uses the measure $dt/t$.

For $g=1/u$ or $G_\epsilon$ let $I_g=\int_s^T g$.
Use fixed $\tau$ up to $l$ for the first differentiation, then
split at $2s$ for the second. The exact identities are
$$
\begin{aligned}
 (I_g)_X &=g(l)-\int_s^l p_g+\int_l^T M g_E,\\
 (I_g)_{XX} &=M_*g_E(l)+\int_s^{2s}q_g-p_g(2s)
                         -\int_{2s}^l B_g+\int_l^T C_g .
\end{aligned}
$$
In particular the second line contains $-p_g(2s)$ because the
logarithm of the lower endpoint of $\int_{2s}^l$ has derivative
$-1$. There is no derivative of the field-dependent estimate for
$V$ in these identities.

For the regular integrand $r=tq(t)/u$ of (2.12), let
$R=\int_s^T r$. Use fixed $\tau$ up to $2s$ for both derivatives.
This gives
$$
\begin{aligned}
 R_X&=-\int_s^{2s}p_r+r(2s)+\int_{2s}^T Mr_E,\\
 R_{XX}&=\int_s^{2s}q_r-p_r(2s)+M(2s)r_E(2s)+\int_{2s}^T C_r .
\end{aligned}
$$
Thus no integral of $M/u^3$ reaches the moving turn.

## Sizes after division by the required scale

Put $i=-1$ for $1/u$ and $i=1$ for $G_\epsilon$.
On the short part $s<t\le2s$, (4.5) gives
$|p_g|+|q_g|\le C(s/k)(k\tau)^{i/2}$
and $|p_r|+|q_r|\le CD s/\sqrt{k\tau}$.
The corresponding endpoint terms have the same bounds with
$\tau=\log 2$, since $M(2s)/u(2s)^2=O(1)$.
From (4.7) the resulting normalized bounds are
$$
 \frac{(s/k)k^{i/2}}{m V^i}\le C_\delta L^{-1+6\gamma},
 \qquad
 \frac{Ds/\sqrt k}{D\omega M_*/V}
     \le C_\delta L^{-1+5\gamma}/\omega=o_\delta(1).
$$
Here $1/\omega\le1/\beta=o(\log L)$.

On $2s\le t\le l$ set $x=t/l$. In (4.6), (4.9) and (4.10) use
$u\ge cV x^\gamma,\ M\le M_*x^{-\gamma},\ N\le Ct$ and
$|Q|\le C(s/k+\delta x^{1-2\gamma})$.
The entries in the last column bound absolute values after division
by the middle column, up to a common constant independent of $\delta$.

| Integrand | Divisor | Bound for the density against $dx/x$ |
|---|---|---|
| $p_g$ | $V^i$ | $\delta x^{1-3\gamma}$ |
| $B_g$ | $m V^i$ | $\delta x^{1-6\gamma}+(s/k)x^{-4\gamma}$ |
| $M r_E$ | $D M_*/V$ | $\delta x^{1-4\gamma}$ |
| $C_r$ | $D M_*/V$ | $o_\delta(\omega)\delta x^{1-7\gamma}$ |

The only growing power gives $O((s/k)L^{4\gamma})$ on integration,
which is $O_\delta(L^{-1+6\gamma})$. The other integrals are bounded
by the displayed prefactors times $1/(1-7\gamma)$.

Above the cut use $x=t/l\ge1$ and $u\ge c\sqrt\delta V\sqrt x$.
The bounds for $M g_E/(mV^i)$ and $M r_E/(DM_*/V)$ are now
$C_\delta x^{-1/2+\gamma}$. Replacing these numerators by
$C_g,C_r$ respectively costs at most an additional factor
$O_\delta(|H|+M/u^2)=o_\delta(\omega)$ by (4.9), uniformly here.
The first derivatives use $m=o_\delta(\omega)$. For the second
derivatives use $D\omega\le d+|\alpha|/V^2$ before adding the two
branches. These estimates preserve $M_*/V$ even when $M_*$
is much smaller on one branch than on the other.
