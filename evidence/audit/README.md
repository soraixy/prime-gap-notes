# Input guide: finite audit

**Source version.** [Zhao Song and Song Yue, Hexagon 2612.02215v1, PDF](https://hexagonmath.org/pdf/2612.02215v1). The reference PDF used for extraction has SHA-256
`779280bbbbdc387b28b7aa933ca86c571022e701741b614d5c46d4bc7c62f228`.
The reference PDF and full text were checked before export. They are neither included nor read by the released verifier. To compare with the source, obtain that exact version and check its digest first.

## Step 1. Tuple, pivots and dense divisibility

- `check_tuple.py` deletes the eleven stated residue classes on [0,162] and checks the 35-shift span. It also performs exact fraction-free elimination on the two A.80 matrices. In `tables.json` the 1,275 entries from Tables 6–13 are the upper triangle of the symmetric matrix; the 300 entries from Tables 14–15 are the strict upper triangle of the skew matrix. Both are in units of 10^-15, in row order. These integer transcriptions are the only source tables required here.
- `check_dense_divisor.py` checks the piecewise-affine shell inequalities at their endpoints and breakpoints, and the two 63-factor lists at every jump. In the counterexample the largest two exponents sum to 0.2998, larger than the order-three ceiling even after the specified enlargement. The test concerns applicability of that theorem, not the size of a prime-counting error.

## Step 2. Original-price balance

`check_balance.py` performs a one-way arithmetic join. None of its inputs is fetched at run time. It has no fallback to the published target values.

| Input | What is stored | What is recomputed |
| --- | --- | --- |
| `a74.json` | Bounds on the price integral, full norms and direct terms, each with its scale. | A.73 correction, all square roots rounded upward; A.75 lower endpoint. |
| `a103.json`, `a103-pairs.jsonl` | 27 bands, each with 55 upper-triangular pair records, three signed intervals per pair in units of 10^-27; tails at original cutoffs in 10^-18 units. | Record hashes, complete unique keys, multiplicity two off the diagonal, integer sums, power-34 tail rescaling and small allowances. The first three bands also feed A.104. |
| `a116.json` | 24 later-band intervals, indexed by their left endpoints, and an upper envelope. | Sum of upper endpoints and the two erasure corrections with upward square roots, followed by A.117. |
| `a179.json`, `a179-modes.jsonl` | 55 cutoffs, an omitted-mode allowance and 2,506 pairs of leading binary64 centers in hexadecimal, with mass, atom and jet guards. | Exactly the requested mode keys, guard checks, exact dyadic summation of principal and alias centers, then the omission allowance and 8 + 12 millionths for projection and arithmetic. |
| A.193 | No imported overall answer. | Subtract the A.117 and trace upper endpoints from the A.75 lower endpoint and round down only at the end. |

The `input_commitment` strings identify the upstream generation manifests. Before export, the original records were checked against these manifests. For A.103 the verifier reinserts that commitment when recomputing each original record hash. For A.179 only the needed numerical fields were exported; the release manifest protects the reduced file. These commitments do not reconstruct the upstream generators.

**Boundary of the evidence.** The integrated inputs, local tail bounds, projection hypotheses, precision allowances and frozen numerical arrays must be assessed separately. Passing the join proves a strict rational inequality on these supplied data. In particular, reading a binary64 center as an exact dyadic does not show that it is close to the quantity it approximates. The comparison and distribution arguments in the original preprint remain mathematical inputs.
