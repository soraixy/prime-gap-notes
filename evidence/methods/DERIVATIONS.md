# Reproduction notes for Local sieve geometry and reciprocal phases

## 1. Charged and uncharged checks

The paper proves the threshold and its asymptotic analytically. In `analytic_pair.py` a floating seed locates each of five uncharged roots, but the signs on both bracket endpoints are checked by rational logarithm intervals. The enclosure uses the positive series for $2\operatorname{atanh}((x-1)/(x+1))$ after range reduction, with a geometric tail. `soft_exact.py` tests five charged examples at or below the half cut. `check_overlap.py` evaluates the overlap determinant at four cuts, including $U=1/2$ and $U=1$. At charge $1/2$ it brackets each gain $M-1$ to width below $5\cdot10^{-10}$. It also checks interval consistency of the critical-constant simplification. Sample brackets are not a proof by extrapolation.

For the ideal $k=36$ comparison, `schur36.txt` contains a positive step function $u_i$ on $N=16{,}384$ equal cells. It was found by numerical iteration; only its positivity and directed row bounds are needed. For zero-based cell $i$ use the following upper bound on the Schur quotient:

$$
\frac{\log(kN/(2N+(k-2)i))}{k-2}
+\sum_{j=0}^{N-1-i}\frac{u_j}{u_i(2N+(k-2)(i+j))}.
$$

The kernel is decreasing on its support. Filling the final partial cell is an upper estimate. The antisymmetric sector is dominated in absolute value by the positive symmetric sector. `check_schur.py` rounds kernel coefficients and logarithms upwards, evaluates all rows by a carry-free integer convolution and verifies $36\lambda_{36}<3.684015$. For each convolution digit the allocated bits exceed the bit length of the product of the largest two entries times the number of summands. No numerical FFT is needed for verification.

## 2. Normalization and the two-channel inequality

Use a fixed admissible tuple of $k$ shifts, with $W$ the product of primes up to a slowly growing $w$ and $W$ polylogarithmic. Work on one permissible residue class modulo $W$. Set $B=(\varphi(W)/W)\log(x^\rho)$. Each squarefree root $u$ coprime to $W$ carries harmonic weight $q(u)=1/(B\varphi(u))$. Roots in distinct slots are mutually coprime. The amplitude is a sum of the sampled profile times the product of its $q$-weights and, at each root prime $p$ in slot $l$, the factor $1-p\mathbf1_{p\mid n+h_l}$. Erasure is harmonic summation over that coordinate. On the associated prime event each erased factor is one for sufficiently large $x$.

Fix two slots $i,j$. At a retained row of physical length $t\le\rho$, write $m$ for the doubly erased amplitude coefficient. Let $Q_0$ be the harmonic mass of the auxiliary two-dimensional triangle of total length at most $\sigma-t$ and $Q_1$ the single-coordinate mass up to $\tau-t$, zero if the cap is empty. Retain coprimality with the row. Assume $\rho<\sigma<1/2$, $0<\tau<1/4$ and $0<\theta<1$. Set

$$
C=(1-\theta)Q_0+\theta Q_1/\rho,\qquad
Z_0=(1-\theta)m/C,\qquad Z_1=\theta m/(\rho C).
$$

The exact identity $Q_0 Z_0+Q_1 Z_1=m$ holds before any limit. Consequently the sum of the two auxiliary amplitudes equals the original one on the specified prime pair. Weighted Cauchy bounds its square by the ordinary square divided by $1-\theta$ plus the conditional square divided by $\theta$. The first is averaged over all admissible integers, the second over integers with slot $i$ prime. In the common normalization the latter costs an extra factor $\rho$. The combined row cost is $|m|^2/C$. The mixing parameter is held fixed across rows; taking a pointwise minimum of two separate integral bounds would not give this argument.

## 3. Passage to the harmonic limit

Use the ordinary harmonic convergence for a bounded regular sampled profile, including convergence of the pair marginal in weighted square mean. The one-coordinate limiting length density is $1/\rho$ in physical length units. For the underlying normalization, see the preliminaries of [Song and Yue, Hexagon 2612.01611v1](https://hexagonmath.org/2612.01611v1). The following estimates explain why the additional coprimality conditions and the new denominator cause no singularity.

For squarefree $P$ write $g(P)=\sum_{p\mid P}1/(p-1)$. Factoring out any squarefree divisor $d$ bounds the harmonic mass of roots divisible by $d$ by $O(1/\varphi(d))$. Expanding the Euler product for $\exp(cg)-1$, its harmonic integral for any fixed $c>0$ is bounded by a constant times

$$
\prod_{p>w}\left(1+\frac{\exp(c/(p-1))-1}{p-1}\right)-1=O_c(1/w).
$$

This holds for a fixed number of coordinates as well. Outside a set of vanishing mass, the retained product $P$ therefore has $g(P)=o(1)$. Collision with those retained primes costs $O(g(P))$ and collision of the two additional roots costs $O(\sum_{p>w}(p-1)^{-2})$. Monotonicity and finite bracketing of the cutoffs give uniform limiting masses $(\sigma-t)^2/(2\rho^2)$ and $(\tau-t)_+/\rho$ on good rows.

To control the exceptional rows, fit two caps of length $(\sigma-\rho)/2$ inside the triangle. Splitting an unrestricted root into its part inside $P$ and the coprime remainder gives the lower bound $c_0\exp(-g(P))$ for the first cap. The second cap, conditional on a first root $u$, has lower bound $c_0\exp(-g(P)-g(u))$. Repeating the splitting argument for the first cap with the additional factor $\exp(-g(u))$ gives $Q_0\gg\exp(-2g(P))$; the unrestricted weighted mass stays bounded below by the moment estimate. The same estimate controls the inverse powers used by the lifts. The factor $1-\theta>0$ keeps the ordinary part available across $t=\tau$.

## 4. Why the single-prime factor is $\rho$

With ordinary normalization $(WB^k/x)\sum'_n$, the error of counting residues in the ordinary square is $O(x^{2\sigma-1+o(1)})$. The ordinary local normalized Gram has diagonal one and off-diagonal $-1/(p-1)$ across labels for the same prime. Distinct squarefree root products are orthogonal in the main term. The deviation of the tensor product from the identity is bounded by $\exp(O_k(g(P)))-1$, which is negligible in harmonic mean.

On the event that slot $i$ is prime, all remaining labels are distinct from $i$. Each lcm modulus is at most $Wx^{2\tau}$. All fixed shift differences have their prime divisors in $W$ for sufficiently large $x$, so the prime is counted in a unit class. Bombieri–Vinogradov applies with fixed slack. The divisor coefficients grow at most polylogarithmically by harmonic summation and the preceding exponential bound. Label multiplicities are bounded by a fixed divisor power. Cauchy–Schwarz combines the unweighted discrepancy sum with the trivial discrepancy bound and a fixed divisor moment; the resulting weighted error is negligible.

At a root prime $p$ outside $W$, set $q_p=1/(p-1)$. Replace the old factor $\psi_{p,l}$ by the centered conditional factor $\phi_{p,l}=1-(p-1)\mathbf1_{p\mid n+h_l}$. Then $\psi_{p,l}=(1+q_p)\phi_{p,l}-q_p$. In harmonic units a dropped prime contributes $-q_p^2$, so all nonempty extensions have total absolute weight bounded by $\prod_{p>w}(1+O_k(q_p^2))-1=O_k(1/w)$. Kept multipliers approach one in harmonic mean by the same moment bound, and deletion only decreases support. The centered conditional Gram at $p$ is $I-q_p\mathbf1\mathbf1^{\mathsf T}$. Its tensor product has the same limiting diagonal interpretation. Compared with the ordinary square, one less harmonic coordinate and one prime constraint contribute $(W/\varphi(W))B/\log x=\rho$.

`check_crt.py` is an exact finite model of the erasure identity and conditional Gram, with primes 7, 11 and 13. It verifies the local algebra, not a distribution theorem.

## 5. The 37-slot (width-168) numerical example

`pair37.txt` begins with the integer ordinary energy $I$ and one auxiliary total, followed by 8,193 nominal degree masses $M_i$. The explicit input assumptions are absolute error at most $2^{90}$ ticks in $I$ and total $\ell^1$ error at most $2^{90}$ ticks in the unnormalized mass vector. This release starts from those assumptions and does not rebuild the original profile convolution. Projection onto nonnegative masses cannot increase the error.

For $N=8192$, $\rho=.296$, $\sigma=.49999$ and $\tau=.24999$, the 35 retained slots put physical length in $[\rho\max(0,i-35)/N,\rho i/N]$. `check_capacity.py` uses monotonicity of the charge, rounds each cell outwards at scale $2^{80}$ and applies the global error times the largest charge over **all** cells. It tests both endpoints of the normalization interval. The ordinary and mixed certificates, respectively, lie in $[.01350780327,.01361358338]$ and $[.01200759189,.01220126517]$. The strict saving concerns the same frozen input and the same pair.

No executable in this directory treats the asymptotic Fourier inequality of section 3 of the methods note as a numerical test.
