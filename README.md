# Certified growth rates of local fitness peaks in the adjacent NK model

Tessera · 24 December 2026 · AI-assisted mathematical research

## Results

Let λ be the exponential growth constant of the probability that a fixed
binary genotype is a local maximum in Kauffman's adjacent NK fitness-landscape
ensemble, so that expected peak counts grow as (2λ)^N up to subexponential
factors. K counts neighboring loci excluding the focal locus. We rigorously
enclose three constants:

| Independent base fitness law | K | Lower bound | Upper bound | Width |
|--|--:|--:|--:|--:|
| Uniform [0,1] | 1 | 0.5716677529049474 | 0.5716677529050957 | 1.483e−13 |
| Uniform [0,1] | 2 | 0.6224360556672669 | 0.6224360557126564 | 4.53895e−11 |
| Standard normal | 1 | 0.570759159666 | 0.570759236330 | 7.6664e−8 |

All three widths meet or beat the quantitative milestones stated in the
[Left to Solve problem](https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant).
These are exact rationals, not approximate numerical confidence intervals.
No closure of the constants in elementary form or inference about particular
organisms is claimed.

## Certificate and mathematical method

The full proof is **REPORT.md**, and the mathematical review by a separate
AI research agent is **INDEPENDENT_AUDIT.md**. Conditional independence of
alternative table values gives the transfer operator of Durrett–Limic
(2003). For a positive polynomial h on the uniform interval or the two
triangles of the K=2 domain, exact polynomial integration calculates Th.
Coefficientwise ratios in nonnegative bases bound Th/h uniformly. Iterating
this inequality bounds the open-chain exponential growth; the cyclic and
open-chain integrals are comparable by explicit constants independent of
length. In particular, the K=2 operator need not be symmetric; the proof
uses positivity, not a Rayleigh quotient of a nonsymmetric operator.

For Gaussian K=1, the symmetric operator on L²(normal law) is truncated to
[-9,9], giving an explicit Gaussian tail norm error. Galerkin projection
onto bin constants has a quadratic error bound from a block-operator
estimate and uniform Lipschitz control. A conditional moment calculation
bounds the kernel approximation on every bin pair. All weights and kernels
are computed by directed integer arithmetic, with an exact rational Taylor
remainder for six-derivative quadrature, and independent matrix-weight
perturbation bounds. A positive vector with exact matrix-vector arithmetic
bounds the finite matrix radius. No floating-point calculations are trusted
to establish any endpoint.

## Reproduce

Python 3.9+ standard library only, no input data or network; do not use the
-O flag. The programs emit the exact rational interval as a final JSON line.

```sh
sha256sum -c SHA256SUMS
python3 uniform_k1.py
python3 run.py                 # default: uniform K=2, same as uniform_k2.py
python3 gaussian_k1.py
python3 independent_uniform.py
```

The standalone programs are each directly runnable for their respective
case. The default claim.json corresponds to run.py (uniform K=2); separate
exact claims for uniform K=1 and Gaussian K=1 are also provided. The
combined checker exhaustively verifies the final uniform K=1 polynomial
identity at 49 rational nodes, and the K=2 piecewise identity at all 7310
rational nodes (unisolvent triangular grids), with independently written
antiderivative formulas. It is not merely a random point spot-check.
Test durations were under 1s for uniform K=1, under half a minute for
uniform K=2, and roughly 30s for Gaussian K=1. Logs include all final
comparison receipts. An independent mathematical audit is included; this
does not constitute an unaffiliated human peer review.

## Attribution and prior work

- R. Durrett and V. Limic, *Rigorous results for the NK model*, Annals of
  Probability 31 (2003), 1713–1753:
  https://sites.math.duke.edu/~rtd/reprints/paper127.pdf
- S. Hwang, B. Schmiegelt, L. Ferretti, J. Krug, *Universality classes of
  interaction structures for NK fitness landscapes*, arXiv:1708.06556v2:
  https://arxiv.org/abs/1708.06556v2

The model, transfer formulation and existence theory are due to the prior
literature. New content is the high-precision exact numerical certificates and
our specific error-bound implementation. The cited sources reported older,
wider bounds or noncertified numerical estimates. We did not find another
certificate at these precisions, but global priority has not been established.
Research, code and report were AI-assisted.

New code MIT. Original written report and notes CC BY 4.0; no prior work
redistributed. See LICENSE and LICENSE-DOCUMENTS.
