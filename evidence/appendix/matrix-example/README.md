# A matrix advantage on one fixed two-profile space

This optional finite example is separate from both manuscripts. It concerns the offsets `(0,12,24,162,174,186)` and width 158. A close window contains offsets at distance at most 158; an independent set has every pair farther apart. All four maximal windows are consecutive triples.

For nonnegative scalar prices whose sum on any independent set is at most one, let $V(t)$ be the largest weight of an independent set of offsets at most $t$. Then $V(h_i)-V(h_i-159)\ge c_i$. The nonnegative increments of $V$ have total at most one. Their mass on $[h_i-158,h_i]$ dominates $c_i$, so a mixture of close windows dominates every such fixed scalar pricing.

The matrix version takes positive semidefinite $B_i,R$ with $\mathrm{tr}(R)=1$ and $\sum_{i\in S}B_i\preceq R$ for every independent set. On a fixed two-dimensional space with ordinary Gram matrix $I$ and erasure matrices $J_i$, the objective is $\sum_i\mathrm{tr}(B_i J_i)$. The code enumerates the independent sets, checks every required 2-by-2 determinant over the rationals, and bounds all scalar windows on **this same subspace**.

**Angular realization.** Use six boxes in the unit simplex, one per offset, and two thin fillers. In box $i$, the two profiles occupy disjoint successive intervals of length $l=1/4$ on axis $i$ and a common thin cross-section. All thin sides have length $\epsilon=10^{-4}$. Assign the thin intervals of each box separate positions, for example $[2j\epsilon,(2j+1)\epsilon]$ for box $j=0,\ldots,7$. After any one erasure, distinct boxes remain separated on some thin coordinate. Choose nonnegative amplitudes for the prescribed rank-one matrix $\eta A_i$, with $\eta=1/16$. This consumes $G_i=(\eta/l)\operatorname{diag}(A_i)$ of the ordinary Gram. Two fillers restore the diagonal to $I$, giving $J_i=\eta A_i+\epsilon(I-G_i)$.

- `witness.py` verifies the scalar ceiling 0.0628 and an explicit higher matrix Rayleigh quotient.
- `joint_exact.py` gives the stronger rational objective `160974132724702502110409 / 2500000000000000000000000`, approximately **0.06438965309**.

This does not compare all possible scalar profiles with all possible matrix profiles. It supplies neither the prime-distribution estimates nor a new prime-gap bound.
