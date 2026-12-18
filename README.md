# Self-Contained Exact Gaussian Mass Maximality for Stable Lattices at Logarithmic Widths and Through Rank 26

**v1.1.0 · December 18, 2026** · [Read the paper](main.pdf) · [LaTeX source](main.tex) · [Standalone verifier](verify.py) · [Revision notes](V110_CHANGELOG.md)

1. **Peiwei Wu** — [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)
2. **Qian Peng** — [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · corresponding author: [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

## Results and scope

All logarithms are natural. A lattice is weakly stable if every nonzero sublattice, including the lattice itself, has covolume at least one in its span. Stability also requires covolume one. No integrality assumption on the Gram matrix is made.

For exponent $a=\pi/s^2>0$, set $\Theta_L(a)=\sum_{x\in L}\exp(-a\lVert x\rVert^2)$. For a weakly stable lattice of rank $n\ge2$, Theorem A proves

$$
\Theta_L(a)\le\Theta_{\mathbb Z^n}(a)\quad\text{if}\quad
\max(a,\pi^2/a)\ge\min\{(n+2)/2,13\log n\}.
$$

Equality holds exactly for isometric copies of the integer lattice. The comparison holds at **all widths through rank 26**. Rank one is direct. The general all-width problem is not resolved here.

- **Eventually in rank:** replace 13 by 10.8. Theorem B also gives $\Theta_L(7.2\log n)\le3/2$ for sufficiently large $n$. These are sufficient conditions, not sharp transitions. The factor $2\pi e/7.2\approx2.37$ compares leading **exponent coefficients** with the sufficient $2\pi e\log(3n)$ bound of Letwin, Reis and Rothvoss, not Gaussian widths or masses.
- **Smoothing:** Section 7 proves $\eta_\varepsilon(J)\le h(J)\eta_\varepsilon(\mathbb Z^n)$ for $0<\varepsilon\le2n^{-12}$, with equality exactly for scaled isometric integer lattices. The range extends to $2n^{-9.8}$ eventually and to all positive errors through rank 26.
- **Near-unit vectors:** for $n\ge20$ the sharp threshold for at most $2n$ nonzero vectors is the strict squared-length window $\lVert x\rVert^2<\frac{n}{n+1}(n+1)^{1/n}$. The normalized dual of the root lattice $A_n$ gives at least $2n+2$ vectors at the closed endpoint.

Regev and Stephens-Davidowitz attribute the reverse Minkowski conjecture to Daniel Dadush (private communication, 2012). Dadush and Regev's formal treatment was posted June 22, 2016. Regev and Stephens-Davidowitz proved the polylogarithmic bound and already asked the stronger all-width question in Section 1.2 of their November 18, 2016 preprint. Their work appeared at STOC 2017 and in the *Annals of Mathematics* in 2024. See Section 1 of the paper for references and the distinction between bounded mass and pointwise maximality.

The paper proves the estimates it uses, assuming standard mathematical background, without invoking an external reverse Minkowski estimate. Section 9 gives the complete finite arithmetic procedure.

## Reproduce the verification

Only Python's standard library is required. The verifier reads no input files and uses no network. All checks run with or without Python optimization.

```sh
python3 -O -I -W error -B verify.py --certificates-only
python3 -O -I -W error -B verify.py
```

The first command checks the finite inequalities using integers and rationals. The second adds numerical diagnostics, examples and a reproducible replay (defaults: `--seed 261029238 --trials 44570`). Use `--trials 0` to omit just the random Gram proposals. A successful run prints `PASS` and exits with status 0.

**EXACT** denotes integer or rational checks. Displayed margins and ratios may be rounded. The exponential routine intersects its reduced Taylor enclosure with $[0,1]$ before outward squaring. A zero lower bound is valid for $e^{-x}$ but precludes inversion. Checks include zero, a tiny positive input, dyadic reduction boundaries and a zero lower endpoint.

For (41), the program checks $by=9869/1000$ at the right endpoint $y$ and verifies the two upward and one downward grid roundings against the original enclosures. It records each $(k,n)$ exactly once and checks the full Cartesian product: 372 intervals, 744 rank endpoints and 9,300 cells. Concavity needs only the endpoints. The strict margins exceed $0.0029174$ at rank 2 and $0.0095442$ at rank 26. The separate rank-27 test at $\pi$ uses outward bounds for $\pi$; the opposite sign is not a counterexample.

**DEC** denotes numerical diagnostics, not rigorous enclosures. The uniform-interval test computes eight positive frequencies through degree 43 and uses symmetry for negative frequencies. Only frequencies 1 and 2 reach the cutoff, at degrees 8 and 34, with three radii each. Finite differences differentiate the scalar reference term, not an unknown maximizing lattice. For large ranks, when the log ratio $d<-1000$, the program compares the gap with a separate $10^{-430}$ bound for $\log(1+e^d)$. It checks the subtraction for precision loss, not all theta truncation and rounding errors. Separately, exact monomial tests at Hermite orders 1, 2, 3 and 8 check the Blaschke derivative and reconstruct $P(1)-P(z)$ from its quotient by $1-z$.

## Supplement: sample comparisons

These examples are separate from the proof. The program makes 14 comparisons for each of 26 labels: **364 visits and 360 distinct label–exponent pairs**. The rank-dependent exponent $(r+2)/2$ repeats 2 for `A2` and 5 for `A8`, `D8` and `E8`. `A3` and `D3` share their rank, squared covolume and coefficients, leaving 25 distinct such keys. Samples involving $\pi$ or logarithms use **rational surrogates**. A common rational exponent can separate two smoothing thresholds by monotonicity without equalling $13\log r$.

### Series and normalization

Write $D=(\det L)^2$ before normalization. The program brackets the squared-length multiplier $D^{-1/r}$ by integer powers; the larger multiplier gives the lower mass. The mass comparisons assume complete coefficients through squared length 180. They neither authenticate a series from its mass nor test every normalized sublattice determinant.

- **Root lattices.** For eight `A` labels, count integer tuples of length $r+1$ by coordinate sum and squared norm, retaining sum zero. The basis $e_i-e_{r+1}$ gives $D=r+1$. For thirteen `D` labels, retain even powers in the integer theta product: squared norm and coordinate sum agree modulo two. Index two gives $D=4$.
- **`E8`.** Adjoin the half-integer translate of $D_8$ by $(1/2,\ldots,1/2)$, giving $D=1$. Flipping one sign interchanges the two parity classes, so exactly half the half-integer tuples contribute. The resulting coefficients at squared lengths $2j$ are checked against $240\sum_{d\mid j}d^3$ for $j\ge1$ through the cutoff.
- **Binary models.** For a doubly even binary code of length $\ell$ and dimension $d$, write $u=c+2z$ with codeword $c$ and integral $z$. Use $(2u+\delta\mathbf1)/\sqrt8$ with $\sum u_i\equiv2\delta\pmod4$. Averaging the unsigned count and the count weighted by $(-1)^{\delta+\sum z_i}$ enforces this condition. For $\delta=0$ the index in integer $u$-coordinates is $2^{\ell-d+1}$, including the parity condition, so after scaling $D=2^{\ell-2d+2}$.
- **`BW16` and `Lambda15`.** Use only $\delta=0$. Affine functions on four bits give two constant words and 30 balanced words. Shortening at zero leaves the zero word and 15 words of weight eight. The dimensions 5 and 4 give $D=256$ and $512$ respectively.
- **`Leech` and `Lambda23`.** Multiply the 4,096 binary messages of degree below 12 by $X^{11}+X^9+X^7+X^6+X^5+X+1$, then append parity. The counts at weights 0, 8, 12, 16, 24 are 1, 759, 2,576, 759, 1. The two sectors $\delta=0,1$ halve the even sector's covolume 2, giving $D=1$. In the equal-coordinate section, 2,048 words have matching first bits. The paired coordinate contributes twice its squared length and no sign. The normal $\sqrt2(e_1-e_2)$ pairs integrally and attains pairing one (choose unequal bits and adjust another coordinate by two). Thus layer spacing is $1/2$, giving section covolume 2 and $D=4$.

Before normalization all models have integral squared shells and spacing at least one. For the binary models, within a sector the differences are integer vectors divided by $\sqrt2$ with even squared numerator norm. Between the two length-24 sectors all 24 numerator entries over $\sqrt8$ are odd, so their squared length is integral and at least three. The root and `E8` descriptions give the same spacing bound directly.

### Tail bounds

- **Integer and shifted sums.** For $q=e^{-a}<1/2$, squares starting at 144 contribute at most $2q^{144}/(1-q)<4q^{144}$ in one dimension. In the triangular shears, splitting the last coordinate modulo seven gives progressions of step 7 or 1. Beyond indices $-12,\ldots,12$ both rays start at distance at least 12, with gaps at least one, so the same bound applies. Ten shears at four exponents give 40 comparisons.
- **Named models.** Disjoint half-balls give the smooth packing bound $C_j=(1+2\sqrt j)^r$ on shell $j$. Its ratio $C_{j+1}/C_j$ is at most $(1+1/j)^{r/2}\le e^{r/(2j)}$. With $q=e^{-aD^{-1/r}}<1/3$, $r\le64$ and $j\ge181$, successive $C_jq^j$ have ratio below $1/2$. Only at the initial shell do we round up: $C_{181}\le29^r$, so $2\cdot29^r q^{181}$ suffices.
- **Gram refinement.** For symmetric $G\ge I/2$, $a\ge3.14$ and rank at most three, the coordinate shell $\lVert z\rVert^2=j$ contributes at most $C_j e^{-aj/2}$. From any stop $J\ge2$ the ratio is at most $e^{3/4-3.14/2}<1/2$. Twice the first majorant suffices. The finite sum counts one representative per antipodal pair and restores its multiplicity.

### Gram controls and replay

The stability filter requires a symmetric rational matrix of determinant one in ranks two or three. It tests $I/2<G<2I$, which also bounds the inverse. Only coordinate axes can then have squared length below one in either form. The diagonal and complementary cofactors test those axes; primal and dual lengths cover all proper ranks here. Rejection need not mean instability. Independently, `refine` checks symmetry and every principal minor of $2G-I$ for nonnegativity. This tail condition allows equality and does not require stability.

**CONTROL** checks two unstable examples. Besides $\operatorname{diag}(2/3,3/2)$, the form $i^2+ij+j^2+4k^2/3$ has determinant one and minimum one, yet its coordinate plane has covolume $\sqrt3/2$. Its mass exceeds the integer reference at rounded $\pi$, 5 and 9. The identity matrix instead gives interval overlap at stop 160, as expected for equality.

**CEGAR** adds coordinate shells until the intervals separate strictly. The default replay retains 21,680 of 44,570 proposals: 14,857 in rank two and 6,823 in rank three, comprising 9,617 distinct Gram matrices and 20,199 distinct matrix–exponent pairs. A reversed or unresolved retained comparison fails the run. These samples establish neither universal bounds nor equality cases.

## Build

The references are embedded in `main.tex`; no bibliography processor is needed. Tectonic may fetch TeX resources on an uncached first build.

```sh
tectonic main.tex
```

Use `tectonic --keep-logs main.tex` to retain the typesetting log. The verification code is independent of the PDF build.
