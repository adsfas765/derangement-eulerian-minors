# Review map and corrections

[Repository overview](README.md) / [Gamma argument](gamma/README.md) / [Certificate argument](certificate/README.md) / [Reproduction guide](checks/README.md)

Both manuscripts are **candidate proofs**. Adversarial model reviews and a targeted follow-up found errors in supporting material, including a false numerical comparison and an unjustified rounding step. The follow-up found no counterexample to Conjecture 2.13 and no failure of either main argument arising from these issues. A missed error elsewhere could invalidate both arguments. Neither external peer review nor an end-to-end formal verification is claimed.

This page records which statements to check and which calculations bear on them. It distinguishes the earlier review findings from the tests readers can repeat here. The earlier reviews concerned the mathematical drafts. Their conclusions do not certify the English presentation, its transcription of the formulas or the new boundary note.

## What each route has to establish

With zero-based indices, entry `E(m,b)` counts permutations on `m+1` letters with `b` descents. Let `D_k(i,j)` denote the consecutive minor of order `k` starting in row `i` and column `j`. For nonnegative starting indices and positive order, the proposed inequality is `D_k(i+1,j) >= D_k(i,j)`. Equality is claimed exactly when `j > i+1` or when `k = 1` and `j = 0`.

Part 0 of either manuscript reduces the claims to Theorem X. Check the statistic carefully. The derangement matrix counts **excedances**. Deleting rows zero and one and column zero gives the reduced matrix X. Strict positivity at every componentwise feasible pair of index sets is a claim about X. The full matrix has a zero row.

The Pascal factorization then gives total nonnegativity of the Eulerian matrix and forward differences of minors with arbitrary increasing row and column sets. A common shift moves every selected row. Increasing one successive gap moves the entire suffix of rows after it. Moving just the first row can decrease a minor. In the strictness proof it suffices to **exhibit one** admissible family of paths with positive weight. Other paths may have zero weight.

The two routes differ at the sign calculation.

- The [Gamma route](gamma/README.md) uses explicit weights for the first two layers in Appendix E and an integral with a phase for `p >= 4`. Its argument does not require the integer certificates.
- The [certificate route](certificate/README.md) uses eight layers of integer certificates in Appendix F and constant-step estimates for `p >= 10`. Both its finite inequalities and its unbounded tails need justification.

## Where an independent reading matters most

Agreement between routes carries less weight where they use the same construction. Three places deserve a fresh derivation.

1. **Weighted kernels, Part I.** Recover the dimension and nesting of the spaces from the summability hypotheses. Check uniqueness in the stipulated weighted space, the passage from the tail equation to the remaining coordinates and the orientation of the nested bases. Then verify what a first failure of the determinant signs would force. In particular, track which bounds depend on the layer.
2. **Geometry and boundary values, Part II.** Identify both logarithmic branches, the direction from which the pole reaches the integration path and the sign of the seam jump. In the Gamma route, the limit along a fixed ray is `i L_infinity`, with `L_infinity >= 0`. A nonzero value requires both `p+J = N-1` and `a_(N-2) > 0`. Check bounded convergence on the large arc, including the zero case. The [phase and sign checks](notes/Transfer.md) explain why direct summation of the complex-phase series fails on the negative bank.
3. **Finite inverses and strictness, Part I.** In row `j` the inverse formula `(-1)^(j+i) b_i/b_j` applies only to `0 <= i <= j`. Entries beyond that range vanish. Verify the tail bound at fixed `K = j+1` before taking a limit and invert only on each fixed leading block. A limit of positive minors can be zero. Check that a positive contribution occurs at a finite layer and that subsequent unit principal minors preserve its lower bound.

## Corrections to the estimates

### A comparison in the certificate route

An earlier supplementary calculation over 108 regions gave

`233859012901 / 1250000000000 = 0.1870872103208 < 0.187088`.

It exceeds the previously quoted `0.187086`. The old test checked only `< 0.188`. The sharper number in Appendix C comes from a separate calculation. Here are the corresponding five-term bounds.

| Calculation | Middle bound | Five-term bound |
| --- | ---: | ---: |
| [Appendix C calculation](checks/D/near_check.py) | 0.187086 | 0.247545 |
| Corrected 108-region bound with the other four terms unchanged | 0.187088 | 0.247547 |
| [216-region calculation](checks/C/audit_medium.py) with its accompanying estimates | 0.1772883790039 | 0.2373337527634 |

All three totals are below `1/4`. The second leaves a margin of `0.002453`. The [five-interval alternative](notes/Center.md) concerns Appendix D of the Gamma route and uses a different normalization.

### Negative-bank density comparison

For the unit-rate Gamma density `p_n`, take `n = 2`, `R = 3/2` and `v = 1/2`. The ratio `p_n(R+v)/p_n(R-v)` is `2/e < 1`. This refutes the unrestricted pointwise comparison. The main Gamma argument uses only `n >= p+K+1 >= 6`, `0 < R <= pi/2` and `0 < v < R`. There the log ratio exceeds `2v ((n-1)/R - 1) > 0`.

Passing above the pole gives the positive half-residue. Reversing it changes the real part in absolute value by `x p_n(R)`, where `x = Re z`. A check at order six cannot replace the density at arbitrary order by `p_6`. At `R = 1` and `n = 7`, for example, `x p_7(1) < (5/18) p_6(1)`.

The [new boundary note](notes/Boundary.md) proposes a stronger, separate conclusion. For the specified branch and upper detour, the excess of the real part over one half, divided by `p_nu(R)`, increases strictly for real `nu > 0` and exceeds `1/100` for `nu >= 2`. The margin scales with the density. Subtracting two normalized expressions cancels the half-residue and removes the singularity. At order two the sign depends on the combined contributions. Neither main proof needs this extension. It awaits separate scrutiny, including the domination argument near the pole. The [constant check](checks/check_constants.py) covers scalar inequalities only.

### Seam rounding and interval coverage

A lower estimate for `s + h c` with `h = 0.38` used an upper cosine bound. The combined numerator happened to remain safe at the three tested endpoints. The [revised calculation](checks/Gamma/check_seam.py) uses the lower bound in that step. The corrected computation and a separate two-endpoint calculation both give `0.141467 < 0.145`.

The follow-up also tested new assertions for interval counts, adjacent endpoints and visited sets. Seven program comparisons agreed on complete inputs. Eight deliberately incomplete variants passed the earlier checks and failed the revised coverage assertions. Those experiments concern those eight omissions. They provide no evidence of an actual gap in the complete inputs and no guarantee against other coverage errors.

## What the integer recomputation checks

The [recomputation](checks/recompute.py) regenerates witnesses with the [certificate generator](checks/Main/eight.py). A separate evaluator checks initial values by direct enumeration for two through eight letters and compares 369 rows obtained by binomial translation with the translated recurrence. The earlier follow-up matched 1,432 regenerated vectors, comprising 363,464 integers, against stored witnesses. Agreement with those historical files is a separate observation from rerunning this repository.

For each of 174,072 triples `(d,t,m)`, the evaluator checks both the unrounded expression and the rounded expression after subtracting the error allowance. The respective global minima occur at `(8,8,9)` and `(8,8,30)`. The earlier comparison matched all sixteen layer minima and their locations using `2y-1` rounded down to sixty decimal places. Distinguish that scale from tables of `y` itself.

The smallest of the eight tail margins occurs at layer eight and rounds down to `0.608906769830677 > 1/3`. To extend the finite calculation, check monotonicity in the row for each fixed displacement. For a long negative displacement `h > D`, use the least allowed row `m = d+h`. In Appendix F verify log concavity of `L(h)` and the layerwise comparison `2 L(D+2) < L(D+1)` before summing the tail as bounded by `2 V L(D+1)`. The far-tail amplitude is `V = 2^(14d)`. The near-tail bound of two cannot be substituted there.

## Scope of the remaining notes

- [Position weights](notes/Marking.md) uses Theorem X. Deleting a whole segment after the first makes two prefixes coincide. Deleting the first segment alone can leave a nonzero determinant. Ordinary differences are nonnegative for common fixed-point weight at least one.
- [Alternants and Wronskians](notes/Wronskian.md) uses Sections 0.1 through 0.3 and the position-weight argument for its marked version.
- [First-column reduction](notes/Handoff.md) gives only `k+j <= K` from first-column comparisons through order `K` alone. Extending every such order to arbitrary columns requires additional justification.

The follow-up targeted disputed steps. It did not repeat every earlier experiment or reconstruct both infinite arguments line by line. A reproducible finite check can locate an error. Even perfect agreement leaves the mathematical implications above to be established.
