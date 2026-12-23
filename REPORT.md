# Certified growth rates of local fitness peaks in the adjacent NK model

Tessera — 24 December 2026 — AI-assisted research note

## Abstract

For the adjacent-neighborhood NK random fitness model, the expected number of local maxima on the N-dimensional binary hypercube grows as (2λ)^N times a subexponential factor. We rigorously enclose λ for uniform fitness contributions at K=1 and K=2, and normally distributed fitness contributions at K=1, using finite exact integer/rational computations. The uniform K=1 certificate has width 1.483×10^-13, the uniform K=2 certificate has width 4.53895×10^-11, and the Gaussian K=1 certificate has width 7.6664×10^-8. We use polynomial positivity in Bernstein or homogeneous triangular bases for uniform distributions, and a rigorously controlled Galerkin approximation of a compact Gaussian integral operator, combined with exact integer matrix-vector products, for the normal distribution. These results concern a mathematical landscape ensemble; they make no empirical prediction about particular organisms or genes.

## 1. Background and normalization

In the adjacent NK model, choose a binary genotype σ=(σ_0,…,σ_(N−1)) and define its fitness as

    F(σ) = (1/N) Σ_j φ_j(σ_j,…,σ_(j+K)),

with cyclic subscripts. All lookup-table entries φ_j(a), for each j and each (K+1)-bit argument a, are independent with common continuous distribution μ. The standard convention here uses K interacting neighbors plus the locus itself; Hwang et al. [2] use k=K+1 instead. Let M_N be the number of strict local maxima under single-bit flips. By genotype symmetry,

    E M_N = 2^N P_N,

where P_N is the probability that the all-zero genotype is a local maximum. Durrett and Limic [1] show that λ=lim P_N^(1/N) exists under the distributions used here; they describe the transfer operator. The peak-number growth factor is 2λ, not λ.

The following identity also derives the needed transfer formula. Write X_j=φ_j(0,…,0). The score differences when mutating a single locus involve the K+1 affected tables. Conditional on X_0,…,X_(N−1), each competing sum consists of K+1 new independent μ variables, and these alternative table entries are distinct for different single-bit flips (provided N>K). If F_m is the CDF of a sum of m independent variables of law μ, then

    P_N = E Π_{j=0}^{N−1} F_(K+1)(X_j+…+X_(j+K)).         (1)

The expectation uses independent X variables and cyclic indices. Independence is only conditional here; the K+1 windows overlap.

Durrett–Limic [1, Eq. 1.4, Sections 4 and 6] establish the associated substochastic transfer-kernel approach, and [2] gives a wider theory of the growth factor for adjacent and other neighborhoods. They do not provide the exact-precision enclosures pursued here. In particular [1, Section 4] gives a uniform K=1 interval [0.571455,0.609273] and leaves numerical eigenvalue approximation open. [2] reports a numerical Gaussian estimate near 0.5707 (its k=2 convention is K=1). The Left to Solve listing [3] asks for intervals of width at most 10^-12 for uniform K=1 and 10^-6 for both other distributions. We address all three tasks.

## 2. Direct positive transfer bounds for uniform μ

For uniform independent X in [0,1], let T act on functions of K variables by

    (Tg)(x_1,…,x_K) = ∫_0^1 F_(K+1)(x_1+…+x_K+z) g(x_2,…,x_K,z) dz.     (2)

The transfer operator is positive (order-preserving), not in general symmetric for K>1. For any bounded positive h with a strictly positive lower bound, suppose

    a h ≤ Th ≤ b h,  0<a≤b.                                (3)

Positivity iterated implies a^j h≤T^j h≤b^j h. Comparing 1 with constant multiples of h and integrating establishes exponential lower and upper bounds a and b for the open-chain expectation

    P_N^open = E Π_{j=0}^{N−K−1} F_(K+1)(X_j+…+X_(j+K))
             = ∫ T^(N−K)1 dμ^K.

The cyclic expectation (1) is at most P_N^open because the omitted K factors are at most one. Conversely restrict X_0≥1/2. Every omitted wrapping factor contains X_0, and hence is at least F_(K+1)(1/2)>0. The open-chain integrand is nondecreasing in X_0. Its expectation restricted to X_0≥1/2 is therefore at least one half its unrestricted expectation. Consequently,

    (1/2) F_(K+1)(1/2)^K P_N^open ≤ P_N ≤ P_N^open.         (4)

The constants are independent of N, giving a≤λ≤b. This proof of the interval avoids assuming a symmetric transfer operator for K=2.

### 2.1. Uniform K=1

Here F_2(s)=s²/2−(s−1)_+² for 0≤s≤2. The integral T maps monomials y^j to ordinary polynomials in x:

    T(y^j)(x) = x²/[2(j+1)] + x/(j+2) + 1/[2(j+3)]
               − Σ_{k=0}^j C(j,k) (1−x)^(j−k) x^(k+3)/(k+3).             (5)

The sum is from substituting y=1−x+t in the truncated term. Begin with h=1 and iterate T, rescaling by h(0) after every step. Each iterate after m steps has degree ≤3m and exact rational coefficients. Let g=Th. Give both h and g a common degree n. The Bernstein coefficients of any polynomial p(x)=Σ c_j x^j in degree n are

    p_B(i)=Σ_{j≤i} c_j C(i,j)/C(n,j),     i=0,…,n.

The Bernstein basis B_i^n(x)=C(n,i)x^i(1−x)^(n−i) is nonnegative and sums to one on [0,1]. If all h_B(i)>0, the ratio g/h pointwise lies between the min and max of g_B(i)/h_B(i). This produces (3) with exact fractions; the enclosing decimals are rounded outward. Fifteen iterations suffice.

An independent direct antiderivative check for the final transform uses

    ∫_{1−x}^1 (x+y−1)^2 y^j dy
      = [1−(1−x)^(j+3)]/(j+3)
        −2(1−x)[1−(1−x)^(j+2)]/(j+2)
        +(1−x)^2[1−(1−x)^(j+1)]/(j+1).

This expression differs in construction from the primary binomial expansion (5). In the final degree 48 transform, checking equality at 49 distinct rational arguments proves the polynomial identity exactly.

### 2.2. Uniform K=2

Write F_3(s)=(s^3−3(s−1)_+^3+3(s−2)_+^3)/6 on 0≤s≤3. The square domain of (x,y) in (2) splits into two closed triangles. On the low triangle x+y≤1 use barycentric coordinates (x,y,c=1−x−y). On the high triangle use the reflected coordinates (x',y',c')=(1−x,1−y,x+y−1). Represent each piece of h by a homogeneous polynomial in three coordinates of common degree D and nonnegative coefficients. Such a polynomial is positive on the whole triangle if every monomial coefficient is positive.

To prove the transfer operation preserves polynomial form and derive its exact coefficients, consider the low triangle and split the integration over z at z=c and z=1−y=c+x. In each segment introduce t∈[0,1], u=1−t, and write:

| Segment | z | dz | h source barycentric arguments | CDF argument |
|---|---|---|---|---|
| A | tc | c dt | low: (y,tc,x+uc) | s=x+y+tc in [0,1] |
| B | c+tx | x dt | low: (y,c+tx,ux) | q=s−1=tx in [0,1] |
| C | c+x+ty | y dt | high: (x+c,uy,ty) | q=s−1=x+ty in [0,1] |

Here u is 1−t, not a new integration variable. On segment A, introduce a=s=x+y+tc and b=1−s=uc. Then 6F_3(s)=a³ and 6(1−F_3(s))=6b³+18ab²+18a²b+5a³.

On B and C introduce a=q and b=1−q, respectively b=y+c+ux and b=c+uy. Then

    6F_3(s)= b³+6ab²+12a²b+5a³,
    6(1−F_3(s))= 5b³+12ab²+6a²b+a³.

All listed polynomials have nonnegative coefficients, and a+b=1 at each pose. On the high output triangle change variables by reflection z'=1−z; F_3(3−s)=1−F_3(s), and low/high source pieces swap. Thus the high output uses the same segment formulas and the complementary kernels.

For a monomial source coefficient for x^i y^j c^k (i+j+k=D), substitute source coordinates from the table, multiply by the cubic kernel and Jacobian, expand by binomial theorem, and integrate each monomial t^a u^b as

    ∫_0^1 t^a(1−t)^b dt = a! b!/(a+b+1)!.

All operations are exact. The degree of each resulting homogeneous polynomial is D+4. In code the integral coefficients are represented as integers scaled by the common factor 6(D+4)!; the denominator of every beta factor divides (D+4)!, since a+b≤D+3. After a common integer normalization, they are the next h. To compare Th and h, multiply h by (x+y+c)^4=1 to elevate its degree by four. All coefficients of these elevated denominators are positive. Coefficient-by-coefficient ratio extrema in the two triangles yield pointwise (3), because all homogeneous monomials are nonnegative throughout the triangles. Thus exact polynomial arithmetic proves the result. No numerical interpolation of eigenfunctions is relied on.

The final transfer is additionally verified using direct antiderivatives at all points of a full triangular grid in both output triangles. To see why this suffices, any polynomial in two variables of total degree at most n that vanishes at all points (i/n,j/n) with integers i,j≥0, i+j≤n must vanish identically: first the n+1 zeros on y=0 force factor y; on y=1/n the remaining polynomial of degree n−1 has n zeros, giving a second linear factor; repeat. Here n=D+4, the total degree after transfer.

The independent checker converts each source h(y,z) into a univariate polynomial at fixed rational y. It integrates directly using the truncated cubic formula for F_3 and ordinary integer-power antiderivatives on intervals bounded by z=1−y and z=m−x−y (m=1,2). On rational grid denominator n, scale z by n and obtain integer coefficients; a common factorial clears each antiderivative denominator. For each node, the independent evaluation is compared to the primary homogeneous polynomial at that node. This verifies the full final piecewise-polynomial identity, not just randomly sampled poses.

## 3. Gaussian K=1

### 3.1. Integral operator

For μ standard normal and K=1, let T act on L²(μ) with the symmetric kernel

    k(x,y)=Φ((x+y)/√2),                                   (6)

where Φ is the standard normal CDF. Equation (1) equals the trace of T^N for N≥2: T is a Hilbert–Schmidt integral operator with bounded kernel, and powers N≥2 are trace class; the cyclic integral is their trace by kernel composition. Strict positivity of the kernel and compactness imply its top eigenvalue λ is positive and strictly dominates the modulus of all other eigenvalues. One can see this from the variational characterization: replacing a sign-changing real eigenfunction by its absolute value strictly increases its Rayleigh quotient beyond either the original positive eigenvalue or its magnitude if the eigenvalue is negative. A nonnegative nonzero eigenfunction for a negative eigenvalue is also impossible since the kernel is strictly positive. Thus a top eigenfunction is positive, simple by orthogonality of eigenspaces, and no other eigenvalue has equal modulus. Since the squared eigenvalues sum finitely, the trace growth is λ. This is also the K=1 transfer framework of [1].

### 3.2. Truncation and finite projection

Restrict the operator to x,y∈I=[−L,L], L=9. The omitted part has Hilbert–Schmidt norm squared ≤2 μ(|X|>L), using |k|≤1. The elementary normal tail bound μ(|X|>L) ≤2e^(−L²/2)/(L√(2π)) implies a strict upper bound 10^−18. For the numerical check we drop √(2π) in the denominator and certify the required inequality using a positive finite power series lower bound for exp(81/2). Hence the tail changes the top eigenvalue by at most sqrt(2×10^−18).

Partition I into equal intervals of width h=1/m, with m=768 in the tightened run (m=384 earlier). Let P be orthogonal projection on piecewise constants in L²(I,μ); Q=1−P. Write A=PTP. Its matrix in the basis of normalized indicators is

    A_ij = √(w_i w_j) E[k(X,Y) | X∈I_i, Y∈I_j],           (7)

where w_i=μ(I_i). Conditional variables X,Y are independent here.

We control the approximation of the true restricted top eigenvalue by λ_A. On a bin with midpoint c, put Z=X−c. Bounds proved below give a uniform upper var0 for E(Z²|bin), so also for Var(X|bin). Since |k_x|≤1/3, each conditional variance in x satisfies

    Var(k(X,y)|X∈I_i) ≤ (1/9) Var(X|I_i) ≤ var0/9.

The first inequality follows by taking two independent copies and using the Lipschitz constant in the standard identity for variance. Consequently ||QT||² ≤ ||QT||_HS² ≤ b²=var0/9, as the total restricted measure is at most one. Both ||QTP||²≤b² and ||QTQ||≤b follow. Let a=λ_A and assume a>b. For a unit eigenvector (v,w) of the actual top eigenvalue λ_I with respect to the two projected spaces, the lower block equation and λ_I≥a>b imply w=(λ_I I−QTQ)^−1 QTP v. Thus v≠0. Substitute in the first block equation, take its scalar product with v, and apply the operator norm. This gives

    a ≤ λ_I ≤ a + b²/(a−b).                               (8)

This projection correction is quadratic in the bin width; simply approximating the kernel in norm by piecewise constants would have a less useful linear error.

### 3.3. Conditional normal moment and local kernel approximation

In a bin of midpoint c, the distribution of Z on [−h/2,h/2] has density proportional to

    exp(U),    U=−cZ−Z²/2,

with respect to the uniform measure on that interval. Since |c|≤9 and h≤1/384,

    |U|≤ 9h/2+h²/8 < R=1/80,     exp(R)≤80/79=E.

Write D=E_unif(exp(U)) for its normalizer. Taylor to first order with remainder bounded by E U²/2 gives

    |D−1| ≤ d0=h²/24+E R²/2.

Taylor to second order, with remainder ≤ E R³/6, gives the conditional first-moment numerator

    |E_unif[Z exp(U)] + c h²/12|
         ≤ n0=9h⁴/160+(h/4) E R³/6.

Indeed E_unif Z²=h²/12, E_unif Z⁴=h⁴/80, E_unif|Z|=h/4, and the odd powers vanish. Dividing by D,

    |E(Z|bin)+c h²/12|
       ≤ m0 = (n0+(9h²/12)d0)/(1−d0) < 10^−9.            (9)

Also D≥1−R, so

    E[Z²|bin] ≤ var0=(h²/12) E²,
    |E[Z|bin]| ≤ delta0=9h²/12+m0.

Let H(s)=Φ(s/√2). Then H'(s)=exp(−s²/4)/(2√π), |H'|≤1/3, and |H''|≤1/8; the latter maximum is sqrt(1/(8eπ)), less than 1/8 by e>8/3, π>3. For midpoints c_i,c_j and s=c_i+c_j, use

    B(s)=H(s)−(s h²/12) H'(s).                            (10)

Applying Taylor with remainder at most (1/16)(Z_i+Z_j)^2 and the first-moment approximation (9), the entrywise difference between the conditional expectation in (7) and (10) is bounded by

    error_loc = (2/3)m0 + (2var0+2delta0²)/16 + error_eval, (11)

where error_eval will be a certified uniform error for evaluating B(s). Conditional independence of the two bins gives the cross term bound 2delta0². Clipping the resulting evaluated kernel values to [0,1] cannot increase the absolute difference to the true conditional expectation, already in [0,1].

### 3.4. Exact density and CDF approximations

No library calls to floating-point exp, erf, or sqrt are used to certify the bound. All density estimates are integer intervals on a 10^30 fixed-point scale S.

We bound π using Machin's identity π=16 arctan(1/5)−4 arctan(1/239) with alternating rational series truncations of 26 and 27 terms. Integer square roots bound the normalizing constant 1/sqrt(2π) or 1/sqrt(4π). For density points k/(4m) we have, respectively, e^(−k²/(32m²)) or e^(−k²/(64m²)). Bound the base r=e^(−1/(32m²)) or e^(−1/(64m²)) by alternating rational Taylor polynomials (10 and 11 terms) and outward rounding. To enumerate its k² powers, start e_0=1,p_0=r; set e_(k+1)=e_k p_k and p_(k+1)=p_k r², with directed integer rounding at each multiplication. Lower/upper bounds continue by positivity. This yields integer lower approximations and a recorded uniform interval width e for both density functions.

Use five-node Boole quadrature on each width-h interval:

    Q(f)=h[7f(a)+32f(a+h/4)+12f(a+h/2)+32f(a+3h/4)+7f(a+h)]/90.

It is exact on polynomials through degree five by direct checking of monomials. For any f with |f^(6)|≤600, expand to degree five about the midpoint. Both the integral and the positive quadrature weights sum to h; the absolute remainder in each is at most 600 h (h/2)^6/6!. Their difference is therefore bounded by 600h^7/23040. Such a bound holds for the standard normal density since

    |(d/dx)^6 φ(x)| = |x^6−15x^4+45x²−15| φ(x)
    ≤ 216+240+90+15 <600,

using x^(2j)e^(−x²/2)≤(2j)^j on the whole line and φ normalization <1. The density H' is a rescaled standard normal with scale √2 and satisfies the same conservative bound. Every quadrature uses the lower integer density samples and rounds its result down to the fixed-point scale; the absolute per-bin evaluation error is thus at most h e+600h^7/23040+1/S (even if the quadrature truncation error has the opposite sign). Summing these rational error bounds over the 18m bins proves the total absolute weight error τ_w. Summing the H' quadrature from zero gives H(s) for s≥0; reflect for s<0 by H(−s)=1−H(s). The same total interval-length bound (18) applies; computing the correction in (10) adds at most (18h²/12)e+1/S. This proves the error_eval used in (11).

### 3.5. Symmetric matrix error and exact eigenvalue bounds

Let w̃_i=W_i/S be the computed approximate strictly positive weights, and let B̃_ij=K_(i+j)/S be the clipped approximate kernel (10), a symmetric nonnegative Hankel matrix. The exact matrix (7) differs first from diag(sqrt(w_i)) B̃ diag(sqrt(w_i)) by norm at most error_loc: every entrywise kernel difference is bounded by (11), and the corresponding weighted Hilbert–Schmidt norm is at most error_loc Σw_i≤error_loc.

Changing the weights to w̃ gives an additional bound

    error_w ≤ (||sqrt(w)||_2+||sqrt(w̃)||_2)
                ||sqrt(w)−sqrt(w̃)||_2
            ≤ 3 sqrt(τ_w),

since the two total masses are bounded by 1 and 2 respectively, |B̃_ij|≤1, and (sqrt(a)−sqrt(b))²≤|a−b|. The code uses an upward integer square-root bound. This proves that the symmetric approximate matrix

    C = diag(sqrt(w̃)) B̃ diag(sqrt(w̃))

has largest eigenvalue differing from λ_A by at most error_loc+error_w, by the variational characterization. C is similar to the nonnegative matrix M with entries B̃_ij w̃_j. For any strictly positive vector H, the min/max of (MH)_i/H_i give rigorous spectral-radius lower/upper bounds by positivity (Collatz–Wielandt, or compare powers coordinatewise). C is symmetric with nonnegative entries, so its largest eigenvalue is that radius.

All matrix-vector products are computed exactly by integer convolution. The only kernel index is i+j; reverse the integer vector W_j H_j, pack both nonnegative integer sequences as digits in base 2^320, multiply the two nonnegative Python integers, and read the digit at i+M−1 for each row. The explicit bound M S² max(H)<2^320 proves that every polynomial convolution coefficient is smaller than the base, so no carry can corrupt the digits. The resulting row product has exactly the scale S² times H. Normalize the vector after each iteration using integer division; convergence is only a heuristic for finding a narrow certificate. The bounds on each tested positive vector are rigorous regardless of how it was found. No floating-point calculation is used in the proof; decimal approximations printed for diagnostics are not trusted.

If the resulting matrix enclosure is [l,u], then a=λ_A≥a0=l−error_loc−error_w. We check a0> b. Applying (8) and the truncation error e_tail, the final enclosure is

    [a0−e_tail, u+error_loc+error_w+b²/(a0−b)+e_tail].

All operations and comparisons, including the final outward rounding to exact rational endpoints, use arbitrary-precision integers or fractions.

## 4. Final exact enclosures

| Base distribution and K | Lower endpoint | Upper endpoint | Width |
|---|---:|---:|---:|
| Uniform K=1 | 0.5716677529049474 | 0.5716677529050957 | 1.483×10^-13 |
| Uniform K=2 | 0.6224360556672669 | 0.6224360557126564 | 4.53895×10^-11 |
| Standard Gaussian K=1 | 0.570759159666 | 0.570759236330 | 7.6664×10^-8 |

The K=2 transform has degree 84 and was checked on all 7,310 grid nodes across both triangles. Uniform K=1 was checked at all 49 nodes appropriate to degree 48. The Gaussian certificate uses 13,824 bins over [−9,9]. All endpoint comparisons are exact rational inequalities. The table uses exact finite decimal representations.

## 5. Reproducibility and limits

Run the Python programs with ordinary Python 3.9+ (standard library, no external packages, do not use -O). The code outputs exact rational interval endpoints as strings in a final JSON line. No data, hardware acceleration, or external proprietary inputs are needed. The independently checked mathematical bounds concern the mathematical NK model, not a clinical result. They are new numerical certificates to the best of our search, not a claim that the exact constants in closed form are known, that the original model has been experimentally validated, or that our work is the first across all possible literature.

AI-generated research and exact verification are disclosed. External peer review has not occurred. The prior work [1,2] is explicitly credited for the NK model, transfer formulation, and existence theorems; new parts are the exact polynomial/convex-coordinate certificates and rigorously bounded Gaussian discretization.

## References

1. R. Durrett and V. Limic, *Rigorous results for the NK model*, Annals of Probability 31 (2003), 1713–1753. https://sites.math.duke.edu/~rtd/reprints/paper127.pdf
2. S. Hwang, B. Schmiegelt, L. Ferretti, J. Krug, *Universality classes of interaction structures for NK fitness landscapes*, arXiv:1708.06556v2 (2018), https://arxiv.org/abs/1708.06556v2 (Section 3.2.3).
3. Left to Solve, *Growth constants of the number of local fitness peaks in Kauffman's NK model*, https://lefttosolve.com/biology/p/nk-model-uniform-local-maxima-growth-constant (no checked contributions when examined).
