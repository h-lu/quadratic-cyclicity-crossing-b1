# Cyclicity across a line of equilibria at infinity in quadratic systems

Haibo Lu · Shanghai Institute of Technology

**Revised manuscript of 15 December 2026.** This directory is self-contained.
Read the [38-page manuscript PDF](output/pdf/crossing.pdf), or browse the [TeX source](crossing.tex), [figures](figures), and [reproduction checks](checks). It reads the same
[TeX abstract](abstract.tex) that can be used separately. The
[verification guide](checks/verification.md) connects the proofs with the
computations and records their limits.

## Build from the repository

Run the commands from the directory containing this README, the Makefile
and SHA256SUMS. The repository supplies all the manuscript inputs and the reference PDF. No source ZIP is needed.

Use Python 3 with the versions in [requirements.txt](requirements.txt),
GNU Make, a TeX installation with latexmk, pdfLaTeX, amsart, Latin Modern,
geometry, mathtools, microtype, TikZ and hyperref, and Poppler utilities
(pdftotext, pdffonts and pdfimages). The commands also use sha256sum
and cmp. Leave Python assertions enabled.

```sh
sha256sum -c SHA256SUMS
make -j1 clean verify
```

The build generates the drawings, runs latexmk to resolve the references,
checks the log and each A4 page, and writes `output/pdf/crossing.pdf`.
The seven Python checks write `build/checks.txt`. Verification ends with a
byte comparison against [checks/results.txt](checks/results.txt).
The commands require no network access once the dependencies are installed.

| Target | Result |
| --- | --- |
| `make pdf` | Generate the figures and compile and check the manuscript |
| `make check` | Run the seven calculations |
| `make verify` | Build and compare the transcript |
| `make kit` | Verify, package the listed sources, and write both checksum files |

The build fixes the date for repeatability. Different TeX, font or compression versions can change the
binary output. The reference environment uses Python 3.14.4, GNU Make 4.4.1,
latexmk 4.87, pdfTeX 1.40.28 (TeX Live 2025) and Poppler 26.01.0.

## Which count applies?

Theorem 1 starts from the quadratic center $\dot x=-y+B_0x^2$,
$\dot y=x(1+y)$. Fix $1<B_0<9/8$ first. We can then choose a coefficient
ball and a tube around the outer boundary so that at most two limit cycles
occur in the tube, counting multiplicities. If the same radii must work as
$B_0\downarrow1$, three cycles are possible. The cyclicity at $1$ is three,
and the upper bound of three holds uniformly on both sides near $1$.

Theorem 2 fixes two parameters of the normalized perturbation. The coefficient
$B$ can vary even at a fixed base value $B_0$. The parameter $k$ governs
turns near infinity. For small $k>0$ write $h=k^{1/3}$. On the saddle side
three cycles are possible precisely for $0<B-1<h b_*(h)$ near $(1,0)$,
where $b_*(h)\to (3/(2\pi))^{2/3}$. The maximum over the remaining
coefficients is two on both boundary branches, including $(1,0)$.

Theorem 3 gives an explicit example. In (1.9) take $b=1/5$, so
$B=1+h/5$ and $k=h^3$. As $h\downarrow0$ the field approaches the
moving center with $B_0=1+h/5$ and all three cycles approach its
outer boundary. With $b=1/4$ this family has only two cycles for
small $h>0$, although the same $(B,k)$ still admits three in other fields.

For the derivative estimates see [the calculation at a turn](checks/variation-bounds.md).
For explicit examples see [the critical field](checks/witness.md) and
[the fixed saddle field](checks/right-witness.md). The numerical integrations
and drawings illustrate the analysis. The proofs are in the manuscript.
