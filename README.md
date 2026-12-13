# Cyclicity across a line of equilibria at infinity in quadratic systems

**One quadratic family, three boundary graphics, and a sharp transition from three limit cycles to two.** This paper studies how the limit cycles born near the outer edge of a center's period annulus change when a parameter crosses $B=1$. At that value, the full equator of the Poincaré disk becomes a line of equilibria.

Haibo Lu · Shanghai Institute of Technology

[Read the paper (PDF, 37 pages)](output/pdf/crossing.pdf) · [Download the reproduction ZIP](output/reproduction.zip) · [Build and verification guide](README.md)

**Cite this version:** Lu, H. (2026). *Cyclicity across a line of equilibria at infinity in quadratic systems* (v1). Zenodo. [10.5281/zenodo.25139914](https://doi.org/10.5281/zenodo.25139914).

## What the paper proves

The quadratic center family is $\dot x=-y+B_0 x^2$, $\dot y=x(1+y)$. Its outer period-annulus boundary gives the elliptic graphic $I_{6b}^1$ for $1/2<B_0<1$, the critical graphic $DI_{2b}$ at $B_0=1$, and the saddle graphic $I_{14}^1$ for $B_0>1$.

| Result | What it means |
| --- | --- |
| **Uniform upper bound of three near the transition** | The same small coefficient and graphic neighborhoods can be used across $B_0=1$. The bound counts multiplicities under general small quadratic perturbations. At the critical graphic, three distinct cycles can occur in a single perturbed field. |
| **Sharp bound of two at each fixed $1<B_0<9/8$** | When the right-hand base parameter is fixed, sufficiently small perturbations give at most two cycles near its marked graphic, and two can be attained. |
| **A sharp two-parameter boundary** | When the normalized parameter $B$ and a second parameter $k$ move together, three cycles remain possible slightly to the right of $B=1$. The right boundary of that region satisfies $B-1\sim (3/(2\pi))^{2/3}k^{1/3}\approx 0.611\,k^{1/3}$. The paper determines the exact local maximum on both sides of the boundary. |
| **Where the outermost cycle goes** | Along an explicit path through the transition, the inner two cycles persist. The outer cycle approaches a two-saddle loop involving infinity and disappears. The paper tracks its approach rate and stability. |

## The common idea

Use a single coordinate system that stays valid at $B=1$. Label candidate orbits by their smallest reciprocal height, $s=\min(1+y)^{-1}$. Starting at the corresponding turning point, follow the flow forward and backward to the same transverse section. The two arrivals match precisely when the trajectory closes. Estimates on this displacement and its derivatives, including through the long passage close to infinity, give a common way to count cycles across all three graphics. The same coordinate also tracks individual cycles as parameters change.

## Reproduce the calculations

The [LaTeX source](crossing.tex) contains LaTeX, vector figure generation, seven Python checks, and their expected output. With Python, the dependencies in [requirements.txt](requirements.txt), GNU Make, latexmk, pdfLaTeX and Poppler installed, run:

```sh
sha256sum -c SHA256SUMS
make -j1 clean verify
```

The build uses the LaTeX `geometry` package for the A4 layout. See the [verification notes](checks/verification.md) for how the algebraic checks, rational witnesses and numerical diagnostics support the paper.
