# Self-Contained Exact Gaussian Mass Maximality for Stable Lattices at Logarithmic Widths and Through Rank 26

**v1.0.0 · December 18, 2026** · [Read the paper](main.pdf) · [LaTeX source](main.tex) · [Standalone verifier](verify.py)

1. **Peiwei Wu** — [0009-0008-3096-1669](https://orcid.org/0009-0008-3096-1669)
2. **Qian Peng** — [0009-0009-2486-2485](https://orcid.org/0009-0009-2486-2485) · corresponding author: [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

Author metadata for each author: `affiliations: []`. Citation records are in [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json).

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

Section 1 compares the results with prior work. The paper proves the estimates it uses, assuming standard mathematical background, without invoking an external reverse Minkowski estimate. Section 9 gives the complete finite arithmetic procedure.

## Reproduce the verification

Run these commands in the bundle directory. Only Python's standard library is required. The verifier reads no input files, uses no network, and also runs by itself in another directory. Use ordinary Python with assertions enabled, not `-O` or `PYTHONOPTIMIZE`.

```sh
python3 -B verify.py --certificates-only
python3 -B verify.py
```

The first command checks the finite inequalities using integers and rational numbers. The second includes those checks plus diagnostics and a fixed replay. The default is equivalent to `python3 -B verify.py --seed 261029238 --trials 44570`. Use `--trials 0` to omit just the randomized Gram proposals. The reference transcript is [verification.txt](verification.txt). To compare it byte for byte:

```sh
python3 -B verify.py > replay.txt && cmp verification.txt replay.txt
```

- **EXACT** denotes rational or integer checks. Displayed margins and ratios may be rounded. The central interval has 372 subintervals and 744 required rank endpoints. The program checks all 9,300 cells for integer ranks 2–26. At rank 27 the necessary condition has the opposite sign at $\pi$; this is not a counterexample.
- **DEC** denotes high-precision numerical diagnostics, not rigorous enclosures. These include derivative, projection, and large-rank probes.
- **CONTROL** checks an unstable determinant-one example. **CEGAR** refines overlapping intervals by enumerating additional coordinate shells. Of 44,570 fixed proposals, 21,680 pass the stability filter in ranks two and three. A rejected proposal need not be unstable. A reversed comparison or unresolved retained case fails the run.

The named-series probes check the specified series and their tails, not all sublattices of each example. The finite tests do not establish general quantifiers, equality cases or asymptotics. Those arguments are in the paper. A successful replay prints `PASS` and exits with status 0.

## Build and integrity

The references are embedded in `main.tex`; no bibliography processor is needed. Tectonic may fetch TeX resources on an uncached first build. The supplied PDF uses Tectonic 0.17.0 and a fixed timestamp. To build in a separate directory and check the shipped files:

```sh
mkdir -p build
SOURCE_DATE_EPOCH=1797552000 tectonic --keep-logs -o build main.tex
shasum -a 256 -c SHA256SUMS
```

The PDF bytes may depend on the TeX engine, fonts and bundle. The verification code is independent of the PDF build. `SHA256SUMS` covers the supplied manuscript, PDF, verifier, reference output, README and citation metadata.
