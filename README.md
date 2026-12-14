# Cyclicity across a line of equilibria at infinity in quadratic systems

Haibo Lu · Shanghai Institute of Technology

**Revised 15 December 2026.** This directory is self-contained.

[Read the A4 paper (38 pages)](output/pdf/crossing.pdf) · [Download the reproduction archive](output/reproduction.zip) · [All versions on Zenodo](https://doi.org/10.5281/zenodo.25139913)
The manuscript is [crossing.tex](crossing.tex). It reads the same
[TeX abstract](abstract.tex) that can be used separately. The
[verification guide](checks/verification.md) connects the proofs with the
computations and records their limits.

## Build from the source archive

Run the commands from the directory containing this README, the Makefile
and SHA256SUMS. The source archive supplies all the manuscript inputs.
The PDF is distributed separately and is recreated by the build.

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

Run `sha256sum -c output/SHA256SUMS` from this same directory when both
the PDF and `output/reproduction.zip` are present. The ZIP contains the
source tree and its own copy of SHA256SUMS. The build fixes the date for
repeatability. Different TeX, font or compression versions can change the
binary output. The reference environment uses Python 3.14.4, GNU Make 4.4.1,
latexmk 4.87, pdfTeX 1.40.28 (TeX Live 2025) and Poppler 26.01.0.

## Which count applies?

For $\dot x=-y+B_0x^2$, $\dot y=x(1+y)$, the entire outer boundary of the
period annulus meets the equator at one point. Its cyclicity under general
real quadratic perturbations is three at $B_0=1$ and two at each fixed
$1<B_0<9/8$. The upper bound of three holds uniformly near $1$, including
on the elliptic side. The pointwise bound of two on the saddle side has
no such uniform neighborhoods.

Theorem 2 prescribes $(B,k)$ in the normalized perturbation and allows the
remaining coefficients to vary. The maximum is two on both boundary branches,
including $(1,0)$. The three-cycle region extends into $B>1$ with boundary
$B-1\sim (3/(2\pi))^{2/3}k^{1/3}$ as $k\downarrow0$. Theorem 3 follows
one particular family in which the outermost cycle disappears while the
same parameter pair still admits three cycles in other fields.

For the derivative estimates see [the calculation at a turn](checks/variation-bounds.md).
For explicit examples see [the critical field](checks/witness.md) and
[the fixed saddle field](checks/right-witness.md). The numerical integrations
and drawings illustrate the analysis. The proofs are in the manuscript.
