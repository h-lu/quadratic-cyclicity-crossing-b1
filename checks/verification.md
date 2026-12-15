# Verification notes for the crossing paper

The [paper](../crossing.tex) contains the proofs of the three
theorems. This note gives a way to check where their quantifiers enter,
how the limiting operations are ordered, and which calculations can
be repeated separately. These notes and the reproducible checks
are separate from the proofs in the paper.

## Scope of the statements

For the classification see Figure 1 and Theorem 3.1 of
[Roussarie and Rousseau](https://doi.org/10.1090/mosc/248).
The [journal text at Math-Net.Ru](https://www.mathnet.ru/eng/mmo576)
uses the original pagination, pp. 205–248. Theorems 1.1 and 3.3
concern the boundary limit periodic set after blow-up. Theorem 1.2
and Section 3.4 treat the whole saddle graphic.
Set the unfolding parameters in their equations (3.1)–(3.4) to zero.
In Section 2 of the present paper, take the zero level of (2.4) for
$t>0$ and then take its closure in the disk. The two ends of the conic
approach the same point $N$ in the positive $y$ direction. Even when
the homogeneous part is radial, the rest of the equator lies outside
the marked set.
The count uses isolated affine periodic orbits, since the unperturbed
center has a continuum of ovals approaching the boundary.

The sharp values in Theorem 1 concern $B_0=1$ and each fixed
$1<B_0<9/8$. The construction in Section 9.2 on the elliptic side
concerns the joint limit $B\uparrow1$, $k/(1-B)^3\to0$ with $k>0$.
For each fixed $B_0$ with $|B_0-1|<1/8$, Theorem 2(3) constructs at least two cycles
with $B=B_0$ and $k=0$.
On that scale Section 8.1 gives the uniform error (8.5) on compact
subintervals of the stated range. Section 8.4 uses $3/4<p<5/4$,
$p=2B_0-1$, in (8.16)–(8.17). Thus the same three test values work
in the construction. Section 11 supplies the matching upper bound
at each fixed $1<B_0<9/8$.

For an upper bound, one can disprove the existence of a pair of open
neighborhoods only by producing counterexamples with fields arbitrarily
close and tubes arbitrarily thin. This is why the upper-bound proofs
take sequences. They permit the phase tube and coefficient ball to
shrink independently.

| Assertion | Which parameters are fixed | Which uniformity is proved |
|---|---|---|
| Theorem 1 at $1$ | The base field and the whole marked set | One coefficient ball in all 12 coefficients and one tube, total multiplicity at most 3 |
| Theorem 1 on the right | Any one $1<B_0<9/8$ | A pair of neighborhoods at that $B_0$, total multiplicity at most 2 |
| Uniform conclusion of Theorem 1 | All sufficiently close base values, including 1 | The same two positive radii work for 3. The explicit path with $0<b<b_\dagger$ excludes fixed radii for 2 on every interval abutting 1 |
| Theorem 2 | Prescribed pairs $(B,k)$ in the coordinates (1.3)–(1.4) | One coefficient neighborhood and one tube at $1$ for the piecewise bound. For every sequence tending to $(1,0)$, choose fields attaining that bound for all sufficiently late pairs. The fields converge to $X_1$ and the cycles to $\Gamma_1$ |
| Theorem 3 | All coefficients follow the specified analytic families | An exact count in one moving tube of fixed radius. In (1.11), first hold $h>0$ fixed and let $b$ increase to its exit value, then consider the behavior of the exponent as $h\downarrow0$ |

To check the example after Theorem 1, take $b=1/5$ in (1.9).
By (1.10) and Theorem 3(2), $1/5<b_{\rm out}(h)<1/4$ for small
$h>0$. The last sentence of Theorem 3 gives convergence to the
moving field and graphic at $B_0(h)=1+h/5$. The two radii for the
pointwise upper bound may depend on that base value. In contrast,
both $b=1/5$ and $b=1/4$ lie below $b_*(h)$ by (1.5), so
Theorem 2(2) permits three cycles for either choice of $b$ when
the remaining coefficients are free.

Near $(1,0)$ the region $n(B,k)=3$ has boundary branches $k=0,\ B\le1$
and $k=h^3>0,\ B=1+h b_*(h)$. Both give $n=2$. At the common endpoint,
Theorem 2(3) realizes two with the pair fixed. Theorem 1 allows the
pair to vary.

## Analytical checks

### Notation across sections

| Where | Quantity to follow |
| --- | --- |
| Theorems 1–3 | $B_0$ locates the unperturbed center. The pair $(B,k)$ refers to (1.3)–(1.4). For $k>0$ the boundary uses $h=k^{1/3}$. The two-cycle construction uses a separate small $h$ with $\lvert k\rvert\le h^{10}$. |
| Section 2 | $\eta(t)$ is the small root defining the turning curve $v=\eta(t)$. The constant $\eta$ in $U_\eta$ is the tube radius. The coefficient $P(t)$ enters (2.3), and $\mathcal P$ is the return map. |
| Sections 3–5 | $n_0+1$ is the list length, including repetitions. $m$ in (1.3) is a field coefficient. The $m$ in [the derivative calculation](variation-bounds.md) abbreviates $m_*=M_*/V^2$ on one branch. |
| Section 4 | $L=l/s$ is a ratio of heights. $H=M_X/M$ and $H_1$ in (4.13) concern variations at fixed height. $\mathcal L$ is the logarithm in (2.10). |
| Sections 6–7 | $H_\epsilon$ in (6.7) is a branch integrand. $\mathcal H$ is the matched intercept at $d=0$ in (7.2), evaluated by (7.8)–(7.9). The product $\varpi=xy$ in (7.4)–(7.5) is called P in [edge_identities.py](edge_identities.py). |
| Sections 7–10 | $L_k$ is the linear coefficient of $S$ in (7.6). $L_1(s)$ is the first variation of $\mathcal L$ in (8.4). The boundary $b_*(h)$ in Theorem 2 and the exit $b_{\rm out}(h)$ for (1.9) are different. |
| Section 11 | In the second normalization $\nu$ is a coefficient of $\dot y$, $k=A(0)$ is local to this chart, and $L_0=\log(k/s)$ is used when $s/k\to0$ with $k>0$. |

### Whole orbits, multiplicities and the section

1. [Section 2](../sections/return.tex) translates a simple equilibrium,
   uses two shears, and rescales space and time. The determinants of the
   two choices of shear equations in Sections 2 and 11 are
   $2B_0-1$ and $(1-2B_0)(B_0-1)$ respectively. Only the first stays
   nonzero across $1$. The normalizations fix the base fields. The
   homogeneous affine maps converge uniformly to the identity on the
   compact disk. The same argument with inverse maps applies to any
   smaller marked tube.
2. For an orbit contained in shrinking tubes, $t$ and $v$ stay in a
   bounded chart. At $w=0$, the sign of $\ddot t$ is the sign of $A$.
   The global minimum first rules out any crossing on the far side
   of the small root $\sigma$. The oriented crossings of a Jordan
   curve with the line $w=0$ alternate, so only one minimum and
   maximum remain. The hits at $t=1$ force passage over the regular
   arc. This works with the one-sided containment condition even
   before imposing Hausdorff convergence.
3. The two local branches stay ordered by (2.8). All intermediate
   turns between proposed cycles can be used at once in (2.10).
   The solutions for the regular arc at the upper end are computed
   from their common right turn. That arc contributes $\log\Phi'$
   even for turns which do not close up. For the first return to
   the turning section one also needs the forward arrival in the
   image of the backward map. This holds near a zero and between
   two zeros by strict monotonicity. In particular the endpoint
   value in (6.9) compares separatrices and need not be the value
   of any finite return map.
4. A zero of order $j$ contributes $j-1$ repeated zeros to the
   log derivative ratio. Between distinct zeros there is at least
   one more by Rolle's theorem. Thus an interval consisting of one
   depth must still be tested. In Proposition 11 a triple zero gives
   a maximum of value zero. Strict negativity of the asymptotic
   slope and positivity of the depth still give $\Pi>0$ in (6.13).
   Strictness at the boundary for $k>0$ uses this detail.

### The two derivatives in the upper bound

- [Section 3](../sections/balance.tex) first obtains (3.1) at the
  deepest chosen critical point by a barrier on the branch with
  negative linear term. The ratio of absolute speeds is not assumed
  bounded in that argument. At smaller depths the same smallness
  follows since the minimum $s$ increases. If $A(s)$ is very small,
  retain both terms in (3.2). This includes $s-\sigma$ arbitrarily
  small.
- When the integral of speed times $d$ is controlled, the relative
  energy comparison on the first listed cycle precedes the moment
  calculation $a/d\to1$. In the remaining case $d/D\to0$, Lemma 6
  gives (3.10). The positive-rate argument uses the sum of speeds
  to cancel $P$. The negative-rate argument uses (3.7) and the
  decay of its common integrating factor. No division by $d$ is
  needed before eventual positivity is established.
- In [Section 4](../sections/derivatives.tex) each cut $l=\delta V^2$
  is chosen for one branch at one turn. Its numerical value is held
  fixed in both derivatives. Near the turn the integration variable
  is $\tau=\log(t/s)$. Above the cut it is $t$. Differentiating at
  fixed $\tau$ gives $\partial_X[E(se^\tau,s)]=-N_1$, while
  fixed $t$ gives $E_X=M$.
  Equation (4.12) bounds $M_*/V^2$ by subtracting the autonomous
  force from $M$. This subtraction avoids a factor proportional to
  the full length of a passage.
- The [derivative calculation](variation-bounds.md) records all moving
  endpoint terms and the powers in each range. Set $L=l/s$
  and $\gamma=1/40$. The short-interval contribution to the second
  derivative in (4.14), relative to $m_*V^i$, is
  $O_\delta(L^{-1+6\gamma})$. The term
  $(s/k)L^{4\gamma}$ has the same negative exponent as an upper
  bound. The worst density for the regular second derivative below
  the cut has power $7\gamma<1$ in $l/t$ against $dt$.
  Above the cut the integral against $dt/t$ already has decay
  $(t/l)^{-1/2+\gamma}$ for the speed term. The small factors in
  (4.9) are used before summing the branches. Thus an exponentially
  small $M_*$ on either one does not invalidate (4.4).
  First fix $\delta$ sufficiently small, then take the sequence
  limit.
- In [Section 5](../sections/upper.tex), when $k\le C s$, (5.3)
  removes the nonintegrable differentiated endpoint by integration
  by parts. The derivative of the reciprocal-speed integral
  dominates even close to a finite saddle. In the interval $I$ of
  Section 3, zeros of $\mathcal L_X$ therefore require $s=o(k)$
  and eventually positive $\alpha$.
  Two such zeros, counted with multiplicity, contradict (4.4).
  This is the upper bound for all real perturbations at $1$.

### Maximizing the number at a prescribed pair

- [Section 6](../sections/scale.tex) needs the comparison on $t=0$
  only for $(B-1)/h$ bounded below by a positive constant.
  In particular $Q_0=w_0/e$ may tend to zero. At the maximum,
  (5.4) and the two distinct upper barriers bound $\alpha$
  by $C d w_0^2$. Equation (6.4) applies to all deeper turns.
  The strict concavity from the maximum to infinite depth
  implies all three signs in (6.13).
- The contraction in (6.11) and the subtracted integrals in (6.9)
  have uniform parameter bounds, including for the derivatives
  in Lemma 13. The convergence of the asymptote (6.10) as
  $X\to\infty$ is used at a fixed field. The proof never assumes
  a uniform exponential rate as $e\downarrow0$.
- [Section 7](../sections/edge.tex) first maximizes the intercept
  under the two matching conditions. It is even in $d$ **after
  matching**. Equations (7.3) and (7.5) give a negative coefficient
  $-2\pi-19Q_0^3$ of $d^2$. The maximum at $d=0$ is the function
  (7.9), with the linear moment (7.8) used to determine $a_1$.
  In particular $\mathcal H=0$ cannot support total multiplicity
  three. The next coefficient of $b_*(h)$ is positive.
- For Proposition 17 a first zero of the logarithm in the first
  gap is used deliberately. The logarithm is strictly negative
  on bounded depth scales and stays negative until that first
  zero. The loss of displacement over one fixed $z$-interval
  is at least a constant times $dh^2$ by (7.14), whereas a
  later increase is $o(dh^2)$. This rules out even one
  bounded scaled minimum at the limiting ratio.

### Realization and changes in the actual cycles

[Section 8](../sections/realization.tex) takes $d=h^{10}$ in both
explicit constructions. The error in (8.5) divided by the scale of
the first variation tends to zero, both for $h^2$ in the three-cycle
test and for $h^p$ in the two-cycle test. The latter covers a whole
compact range of $B$ containing $1$, and allows $|k|\le h^{10}$.
The signs are obtained with one set of coefficients for all tests
in each field.

[Section 9](../sections/attainment-edge.tex) covers the two rates
outside compact subsets of $-\infty<b<b_{\rm c}$. Near the exact
boundary the matching at $s=0$ is performed with fixed $h>0$.
The positive contribution $Q_0/2$ in (9.3) is needed for the
initial test. After all four strict signs are secured the amplitude
is taken small for that one pair, however close to the boundary.
For $b\to-\infty$ the energy variable $y$ defined in (9.4) allows turns
much smaller than any power of the coefficients. The final
subsequence argument in Section 9 gives the assertion for every
sequence of pairs, including sequences alternating between regimes.

[Section 10](../sections/loss.tex) fixes the coefficients by (1.9).
The first two brackets remain in a compact positive range of $z$.
For $b\ge1/5$, the limit of the true displacement at fixed field and
infinite depth is $d\mathcal D$. The proof of (10.3) uses the moment
with the $w_0$ contribution subtracted before differentiating in $b$.
Its sign change occurs at a simple zero. The necessity of
$\mathcal D<0$ excludes an extra crossing anywhere in the tube at
or beyond that zero. For the loss rate, the two positive exponents
are $\nu_\epsilon=-e F_\epsilon'(v_\epsilon^*)/v_\epsilon^*$ and
$\nu_+-\nu_-=-d w_0\Sigma>0$. At fixed positive $h$ the slower
one determines the power in (1.11). The equatorial segment (10.4)
is recovered by taking all intermediate speeds at heights tending
to zero. This interval would be missed by looking only at the
limiting affine arc.

[Section 11](../sections/right.tex) uses a different chart at a fixed
$1<B_0<9/8$. The two weighted means in (11.3) and (11.4) differ by
$R_0(p_0-1)/(2(p_0+2))>0$. The gap and the available decay exponent
both tend to zero at the critical value. This comparison gives the
pointwise bound of two, even when the physical turns are on vastly
different scales.

## Reproducible calculations

Run the commands in the [README](../README.md) in the paper directory.
The saved [transcript](results.txt) is produced by the seven checks
in the Makefile. Run Python without optimization, so that assertions
remain enabled.

| File | What it checks |
|---|---|
| [identities.py](identities.py) | Exact pullback of both affine charts, rank, energy and first variation, the comparable-turn moment, and differentiation identities |
| [edge_identities.py](edge_identities.py) | Matched cubic, coefficient $-19$, speed identity, $17/9$ correction and elliptic-side corner calculation |
| [transition_bounds.py](transition_bounds.py) | The limiting sign tests for the prescribed path, its endpoint polynomial by two formulas and rational enclosures of $b_\dagger,b_{\rm c}$ |
| [witness.py](witness.py) | Auxiliary rational comparisons for (W1)–(W3), the four signs and the distance bounds in [the critical example](witness.md) |
| [right_witness.py](right_witness.py) | Auxiliary rational comparisons for (R1)–(R3), the three signs and the distance bounds in [the saddle example](right-witness.md) |
| [edge_values.py](edge_values.py) | Numerical comparison of the moment and the intercept via a beta integral with a hypergeometric factor and a separate real quadrature after endpoint regularization |
| [flow.py](flow.py) | Numerical integration of the two arcs of the polynomial system (2.1) multiplied by $t$, using the full coefficients (1.9) |

### From the finite arithmetic checks to the two examples

The two witness scripts check constants and sign margins by rational arithmetic.
The two linked notes justify continuation along the real arcs and
derive the error bounds for the stated coefficients. Neither (8.5)
nor Section 8.5 specifies a numerical threshold for $h$.

Both notes use the arrival energies of (2.10) on $t=1,\ w<0$.
Write $\Phi_1$ for the transition from $t=1,\ w>0$ through the right
turn back to $t=1,\ w<0$. The displacement denoted by $\Delta$ in
both notes is
$$
 \Delta_1(s)=\Phi_1(E_+(1,s))-E_-(1,s).
$$
The subtracted energy comes from tracing the negative branch
backwards from the same minimum $s$. Each note verifies that the
two arrivals exist and are transverse throughout its test interval.

- **Critical example.** Use (8.1) and (8.12) with $B=1$, $h=10^{-12}$,
  $k=h^3$, $d=h^{10}$ and $s=k\exp(-V^2/(2h))$ for $1/4\le V\le3$.
  In [Sections 1–3](witness.md), (W2)
  bounds the error in the energy equation. Integration gives (W3).
  Splitting its integral at $t=k$ gives (W1),
  $$
  \left|\frac{\Delta_1(s)}{dh^2}-
  \left(\frac{2\pi}{5}-2\pi V^2+\frac{14}{3}V^3-\frac25 V^5\right)
  \right|<10^{-3}.
  $$
  At $V=1/4,1,2,12/5$ the signs are $+,-,+,-$. The transcript
  lists the corresponding $z=V^2/2$.
- **Saddle example.** Use (8.1) and (8.13) with $B=17/16$, $p=9/8$,
  $h=2^{-128}$, $k=0$, $d=h^{10}$ and $s=hz$ for $2^{-64}\le z\le2^{32}$.
  In [Section 1](right-witness.md),
  integrating (R2) with weight $t^{p-1}$ gives (R3),
  $$
  \left|\frac{\Delta_1(s)}{2dh^p}
    -\frac{D_1(s)|_{T=1}}{2h^p}\right|<2^{-400},
  $$
  where $D_1$ is the first variation in (8.3). The three moment
  bounds in Section 2 of that note give (R1) and signs $+,-,+$
  at $z=2^{-64},1,2^{32}$.

At a zero both arrivals have the same $w=-\sqrt{2E}$, so the
arcs join. The sign changes give isolated zeros in disjoint open
intervals because the displacement is analytic and nonconstant.
The unique minimum distinguishes the resulting orbits. This gives
at least three distinct cycles in the first field and at least two
in the second.

The coefficient distance is the maximum absolute difference among
the twelve real coefficients. It is less than $2k$ in the first
example and at most $2d$ in the second. For the orbit distances,
[Section 4 of the first note](witness.md) and
[Section 2 of the second](right-witness.md) compare both branches
at common heights and use the nearer turn for the missing heights
in each direction. Normalizing $(-v,1-t,t)$ on the hemisphere
converts the chart bounds $7h$ and $7\sqrt{s}$ into spherical
Hausdorff distances less than $50h$ and $50\cdot2^{-48}$ from
$\Gamma_1$ and $\Gamma_{17/16}$, respectively. These estimates
apply only to the constructed cycles. The radii in the upper
bounds remain existential.

### Numerical comparison of the boundary integrals for positive $k$

For the scalar integral comparison only three values $h=10^{-2},10^{-3},
10^{-4}$ are used. The program recomputes roots with 50 and 32
decimal digits of working precision and compares the two integral
evaluations at the root and at $b_{\rm c}$. The observed agreement
threshold is absolute $10^{-26}$. The sign and uniqueness proofs for
all sufficiently small $h$ use the estimates of Section 7.

### Direct integration as an independent diagnostic

The last program uses $h=0.005$ and the original variable $v$ of
(2.1), with $q=v-dv^2-\mu(1-t)^2$. It integrates
$$
t'=tq,\qquad v'=F(t,v)=vq+t(1-t)-m(1-t)^2-Bv^2+atv.
$$
From $(s,\eta(s))$ it follows both time directions to the next
$q=0$ at large $t$, recording $(t_{R,+}-t_{R,-})/(dh^2)$.
At $b=0.20$ the four choices $z=0.02,0.6,2.4,6$ change only
$s=k\exp(-z/h)$. In the regular domain of the paper the exact
turn difference has the sign of $\Delta$. In fact the negative
arrival energy at $T$ as a function of right turn $t_R$ has
derivative $-A(t_R)/t_R$ times a positive exponential, as in (3.8).
Evaluating this increasing function at the two right turns gives
the two terms of (2.10). The difference need not equal $\Delta$
in magnitude.

For the separatrices solve $F(0,v_*)=0$ near the two values
$\pm h/\sqrt b$. At a small positive cutoff $\epsilon$ start at
$v_*+\epsilon F_t/(q-F_v)$, using values at $(0,v_*)$. This is
the tangent approximation from $tq\,dv/dt=F$. The two eigenvalues
in this time scale are $q,F_v$, so the exponents checked independently
are $-F_v/q$. The separatrix test at $b=0.25$ gives a negative
split at this $h$, although $P_\dagger(2)=24-38\pi/5>0$ in the
limit. A finite-$h$ zero cannot be located by simply using the
limiting polynomial.

The integrator recursively computes Taylor coefficients by polynomial
convolution in time. Each step has absolute length
$c/(\sqrt{t+k}+|v|)$. The two runs use (decimal digits, degree,
$c$, cutoff) equal to $(54,40,0.55,10^{-23})$ and
$(68,50,0.41,10^{-30})$. Bisection in the last step locates
the turn. The observed difference between runs is below $10^{-12}$
in the printed normalizations. Neither the truncation nor event
detection is certified. The calculations give no rigorous bracket
for the true exit or a proof of a cycle count at this $h$.

### Figures and document checks

The [figure source](../figures/transition.py) generates the introductory
disks and both numbered figures in TikZ. Each disk shows (1.2) at one
base value. Set $x=\tan a$ and multiply $(x,y,1)$ by $\cos^2 a$ to
obtain $(X,Y,Z)$. The plotted coordinates are
$(X,Y)/(Z+\sqrt{X^2+Y^2+Z^2})$, up to the radius of the drawing.
This is stereographic projection of the normalized hemisphere from
the south pole. At $a=\pm\pi/2$ the displayed point is $N$. The
highlighted rim of the middle disk indicates the line of equilibria.
The two [parameter diagrams](../figures/parameters.tex) illustrate
(1.6). On the left, for $k>0$ the horizontal segment has length
$h b_*(h)$ in $B$, where $h=k^{1/3}$. On the right the vertical
coordinate is $B-1$ and the horizontal coordinate is $h$.
The arrows follow a fixed $B>1$ and the path $B=1+h/5$.
Both drawings use the same schematic boundary profile with a positive
linear and quadratic term in $h$. The scales are arbitrary. Use
(7.8)–(7.9) to compute the actual boundary.

Figure 1 evaluates two analytic functions by
cubic Hermite interpolation in 64 subintervals. The interpolation
remainder from the fourth derivative is checked separately from
roundoff. Figure 2(a) uses double precision and 55 bisections on
the indicated sign intervals of (10.1), with the terminal test
capped at $v=3$. Each curve uses 64 segments, with an additional
midpoint check. For the integral substitute $u=vt$ and use
$x=bv^2$. For $j=0,2$ evaluate
$$
  \int_0^1\frac{t^j(1-t^2)}{1-xt^2}\,dt .
$$
For $|x|\le1/4$ the code uses the first 32 terms of the geometric
expansion. Elsewhere it uses the elementary arctangent or hyperbolic
arctangent formula and the endpoint value at $x=1$. The code
checks the residuals at computed roots below $2\cdot10^{-12}$ and
checks that the midpoint discrepancies in the drawing are below
$0.002$ cm. These are rendering diagnostics. Figure 2(b) draws the
limiting parabolas by polynomial segments with their exact endpoint
slopes and indicates the direction of the connections. The open
point in Figure 2(a) is not a cycle.

The PDF checks use the final TeX log and Poppler to check each page
for portrait A4 dimensions and to detect unresolved
references, font embedding problems, unexpected raster content and
out-of-page text. The build fixes the PDF date and packages only
the files explicitly listed in [make_kit.py](make_kit.py). All paths
for the build and the checks are local to the unpacked directory.
