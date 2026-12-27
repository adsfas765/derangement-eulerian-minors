# Derangement minors and forward differences of Eulerian minors

**An anonymous, AI-assisted attempt at Brenti's Conjecture 2.13, with proposed extensions and equality cases**

> **Unverified research draft. A fatal error is possible.** The central question is whether the matrix that counts derangements by excedances has nonnegative minors of every order. The manuscripts below propose two arguments for that assertion. They share several steps, so a single error could invalidate both. No external peer review, independent human certification or end-to-end formal verification is claimed.

[Main argument (PDF)](Gamma.pdf) / [Read by section](gamma/README.md) / [Review map and corrections](Review.md) / [Finite checks](checks/README.md)

## A note to readers

This is a working document for people who would like to check a mathematical argument. Please feel free to start with the step you find least plausible. A single well-specified objection can be more useful than a verdict on the whole manuscript. There is no expectation that anyone will read the entire repository, run the programs, supply a repair or respond at all.

AI systems, including OpenAI Codex, played a substantial role in the mathematical exploration, construction of the arguments, writing, programming, adversarial checks and preparation of this edition. It would be misleading to describe their role as proofreading. In particular, a fluent explanation can conceal an invalid implication, and the same appealing mistake can survive several rounds of review. No inference about mathematical reliability should be drawn from the number of drafts, their length, the extent of the calculations or the confidence of the prose.

**If the argument breaks on page one, a precise explanation of why would be a useful outcome of sharing it.** Elementary objections are as welcome as technical ones. A faulty argument can still contain a useful reduction, and a true conjecture can have a completely invalid proposed proof. Please assess those questions separately. The decision to circulate this material and the responsibility for how it is described rest with the person posting it. No personal credentials are offered as evidence.

The word "theorem" inside a manuscript identifies the claim under examination. Words such as "proof", "hence" and "suffices" mark the proposed logical structure. Each implication remains open to challenge. If a step is unsupported, the burden of establishing it stays with this draft. A reader who points out a gap need not find a counterexample to the conjecture. If you need an established result for another argument, please verify the needed part independently or state the dependency as a hypothesis.

The reason for making the details available is that a sign, a missing endpoint or a change in the order of two limits may settle the fate of the argument. The [review map](Review.md) records actual mistakes found in supporting material, the narrower claims that survived those objections and where to look for further errors. This English edition introduces its own risks of transcription, notation and typesetting. A successful check of an earlier draft cannot rule those out.

## The proposed result in one example

Index rows and columns from zero. Entry `E(m,j)` counts permutations of `m+1` letters with exactly `j` descents. Entries outside the triangle are zero. The first four rows are

```math
\begin{pmatrix}
1&0&0&0\\
1&1&0&0\\
1&4&1&0\\
1&11&11&1
\end{pmatrix}.
```

Choose rows 0 and 2, and columns 0 and 1. The determinant is 4. Move **both** rows down by one and it becomes 10. Increase just the gap between the original rows by one and it becomes 11. Move only the first row down by one and it falls to 3. This last operation decreases the gap. The distinction matters even at order two.

## What is being claimed

For integers `i,j >= 0` and `k >= 1`, let the contiguous minor be

```math
D_k(i,j)=\det\bigl[E(i+a,j+b)\bigr]_{0\le a,b\lt k}.
```

The proposed answer to [Brenti's Conjecture 2.13](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10) is

```math
D_k(i+1,j)-D_k(i,j)\ge 0.
```

**Equality is claimed exactly when** `j > i+1` **or** `(k,j) = (1,0)`. In the first case both determinants vanish by triangular support. The second is the constant first column. At the boundary `j = i+1`, the difference is strictly positive.

The more general statements concern arbitrary strictly increasing nonnegative row and column lists `I` and `J` of the same length `h >= 1`. We use *totally nonnegative* to mean that every finite square minor is nonnegative, including minors with structural zeros.

| Claim | Precise scope |
| --- | --- |
| Derangements | Let `T(n,b)` count derangements of `n` letters with `b` excedances, including the empty permutation. The proposed Theorem X concerns `X(m,j) = T(m+2,j+1)`. Its minors are claimed to be positive exactly when each selected row index is at least the corresponding column index, and zero otherwise. The full matrix `T` would then be totally nonnegative. Row 1 of `T` is zero. |
| Eulerian triangle | The order-zero claim gives Conjecture 2.12. The same componentwise criterion for strict positivity is proposed for `E`. |
| Common shift | Put `f(t) = det E[I+t,J]` for integers `t >= 0`. Every forward difference of every order is claimed to be nonnegative. At zero, order `q` gives a positive value exactly when `i_a + q >= j_a` for every `a`, subject to the constant case below. |
| Independent gaps | Use the variables `g_1 = i_1+1` and `g_a = i_a-i_(a-1)` for `a >= 2`. Increasing `g_a` shifts rows `a` through `h` together. Any mixed forward difference in these variables is claimed to be nonnegative. |
| More general motions | At each step allow a nonzero vector of nonnegative integer row increments in weakly increasing order. Mixed differences for any finite sequence of such steps are claimed to be nonnegative. Strict positivity is governed by feasibility of the final row list, with the same exception. |

For the gap statement, let `F(g)` be the minor, and let the orders `q_1,...,q_h` be nonnegative integers. The proposed strictness criterion for `J` other than the singleton list `(0)` is

```math
\Delta_1^{q_1}\cdots\Delta_h^{q_h}F(g)\gt 0
\quad\Longleftrightarrow\quad
i_a+\sum_{b=1}^{a}q_b\ge j_a\quad(1\le a\le h).
```

For `J = (0)` the minor is 1 and every difference of positive total order vanishes. The statements include order zero. There is no general claim for independently increasing an arbitrary single row or for moving the columns.

## How the argument is organized

One can inspect the combinatorial deduction without accepting any analytic claim. First choose the nonfixed points of a permutation and relabel them in increasing order. This gives a Pascal factorization

```math
E(m,j)=\sum_{\ell=0}^{m+1}\binom{m+1}{\ell}T(\ell,j).
```

[Part 0](gamma/01-results.md) assumes Theorem X temporarily. Cauchy-Binet separates the two sets of minors. Inserting rows successively lets one handle each gap by a separate matrix factor. One positive family of paths suffices for the proposed strictness implication. This argument explains why the derangement matrix is the central issue. The transfer for common shifts has a prior source, credited below.

[Part I](gamma/02-kernels.md) proposes to construct a nested family of solution spaces, extract a leading-coefficient obstruction from a failure of positivity, and recover the target matrix on finite leading blocks. Strict positivity needs a contribution that stays bounded away from zero in the limit. The sign argument used to rule out the obstruction differs between the two versions.

| Read | Role and dependencies |
| --- | --- |
| [Gamma manuscript](Gamma.pdf) / [10 sections](gamma/README.md) | The primary route uses two explicit weights and a phased Gamma integral for `p >= 4`. It is intended as a proof by hand. All scalar estimates still need justification. The programs provide optional checks. |
| [Certificate manuscript](Certificates.pdf) / [10 sections](certificate/README.md) | A second sign argument uses eight layers of integer certificates and constant-step estimates for `p >= 10`. Read its appendices together with the five [required programs](checks/README.md). The infinite tails need a mathematical proof even if all the finite inequalities pass. |
| [Supplementary notes](Supplements.pdf) / [6 sections](notes/README.md) | Consequences, alternative estimates, limits of tempting reductions and a later extension. These notes have different hypotheses and review histories. Neither main argument requires the later extension. |

Both manuscripts include the common material so that either can be read on its own. Agreement on the shared construction is weak evidence for that construction. The proposed 2.13 arguments do not assume a separate proof of 2.12. The earlier Eulerian question reappears as a consequence here.

## Additional claims and their limits

- [Position weights](notes/Marking.md) treats weighted fixed points, deletion of marked positions and coefficientwise statements. The range for ordinary forward differences with a common fixed-point weight matters. A weight strictly between zero and one already gives a decreasing first column.
- [Alternants and derivatives](notes/Wronskian.md) discusses Schur support, derivative minors, translation, Stirling numbers and the normalized Wronskian. The proposed absence of positive real roots depends on the earlier sign claims.
- [Phase conventions](notes/Transfer.md) records sign checks and a divergent series that cannot be used directly. [A five-interval estimate](notes/Center.md) gives an alternative calculation for one part of the analysis.
- [First-column reductions](notes/Handoff.md) separates finite ranges from general deductions. Two negative determinants concern auxiliary matrices. They show why certain stronger shortcuts fail.
- **Later, separately provisional.** The [real-order boundary note](notes/Boundary.md) proposes monotonicity of a normalized Gamma boundary value, a density-relative margin for orders at least two and a unique crossing. It was added after the principal adversarial review. It does not restore the false unrestricted pointwise density comparison discussed in [Review.md](Review.md).

## A suggested route for a skeptical reader

1. Try to break the passage from uniqueness in the weighted space to the oriented finite inverse rows. Check the index restrictions, dependence on the layer and order of limits.
2. Recompute the boundary value with the pole detour drawn explicitly. Check the sign of the half-residue, the two traces at the seam, the zero leading term and the estimates that permit taking limits under an integral.
3. In the alternate argument, verify that the finite regions actually cover the asserted domain. Trace the constants from the appropriate checker to the final sum. In particular, two distinct computations give different middle bounds.
4. For strictness, follow a positive minor through subsequent layers. For the mixed differences, test the constant column, a zero leading column paired with other columns, and equality at the support boundary.

The [review map](Review.md) gives specific formulas, counterexamples to overstatements and corrected bounds. An objection to a supporting calculation might be local. An objection to the construction shared by both manuscripts could be decisive. Neither consequence should be presumed before tracing the dependencies.

## Reproducing the finite calculations

From an extracted copy, use Python 3.10 or later with its standard library. Inspect any downloaded program before running it. The commands below check the inventory, run the finite part of the certificate argument and separately regenerate and test its vectors.

```sh
python -I -B -S verify.py strict
python -I -B -S verify.py backup
python -I -B -S verify.py rebuild
```

The [program guide](checks/README.md) lists all groups, including `all`, and explains the checks and their limitations. The eight-layer reconstruction uses 1,432 vectors with 363,464 integer coordinates and tests 174,072 row inequalities in each of two forms. An implementation can faithfully check the wrong formula. The relationship between each calculation and the proof is itself a mathematical claim. The [digest list](SHA256SUMS.txt) detects changes relative to this copy. It provides no independent authentication or mathematical guarantee.

## Sources and credit

- Francesco Brenti, [*Some open problems on Coxeter groups and unimodality*](https://www.samuelfhopkins.com/OPAC/files/proceedings/brenti.pdf#page=10), Conjectures 2.12 and 2.13. The convention for the first row is important.
- For the classical fixed-point decomposition see [R. P. Stanley, Proposition 2.4, equation (8)](https://math.mit.edu/~rstan/pubs/pubfiles/89.pdf#page=7). For the derangement polynomials and their recurrence see [Liu and Wang, Section 3.3](https://arxiv.org/pdf/math/0509207#page=9).
- **The common-shift transfer is prior work.** [g4nesh, *math-commons*, monotone.md](https://github.com/g4nesh/math-commons/blob/5cc97167835a34f42b0a334daf8497234b095ec1/research/brenti-eulerian/monotone.md) already gives the conditional passage to arbitrary orders of forward differences by Pascal factorization. See also [the transfer formula](https://github.com/g4nesh/math-commons/blob/c9bd39a0663f8e8779605b84887be03875ec68c3/research/brenti-eulerian/monotone.md#L17-L26). The relevant premise can be restricted to a fixed column family. This draft proposes to establish the needed derangement signs for every family. It claims no novelty for the transfer.
- Related finite-order work includes [Jianxi Mao's paper on order three](https://arxiv.org/abs/2608.29224), [g4nesh's order-four notes](https://github.com/g4nesh/math-commons/blob/5cc97167835a34f42b0a334daf8497234b095ec1/research/brenti-eulerian/order-four.md) and the [LuxenAI finite-order addendum](https://github.com/LuxenAI/math-commons/blob/c77e2a44f4af131c9a40be6ea344d9d9a218cedd/v2/research/brenti-2026-12-15/order10plus/ADDENDUM.md). Distinguish the Eulerian and derangement matrices when comparing results.

This short reading list may omit relevant work. The repository makes no claim to be first, to have found all related work or to have settled the status of any conjecture. Public notes can change or disappear. No cited person or project is represented as a collaborator, reviewer or endorser. Earlier sources, including stronger results or equivalent formulations in other notation, are welcome.

## Corrections, citation and discussion

If you report a problem, a useful report identifies the version, file, section and formula, the hypotheses you used, and the first implication that fails. A short example, exact calculation or missing hypothesis is especially helpful. For code, include the command, interpreter version and the first discrepancy, with local paths or identifying information removed. If PDF and Markdown disagree, please give both locations and treat the disputed passage as unresolved.

Please describe this work, if mentioned elsewhere, as an **unreviewed AI-assisted candidate** and identify the exact revision. Please avoid announcing a solution on the strength of this repository, treating a lack of objections as acceptance, or attributing the claims to the people who posed or studied the problem. There is no undertaking to maintain this repository, reply to issues or issue a corrected version. Silence carries no mathematical meaning.

If quoting a passage, forwarding a PDF, translating a section or sharing a screenshot, please keep the provisional status and the AI disclosure visible. A useful short description is *an anonymous, AI-assisted attempt at Brenti's Conjecture 2.13 via derangement minors, circulated for scrutiny*. If a gap has been reported, please mention it alongside the affected claim.

The text is anonymous so that the discussion can stay with the arguments. Criticism of any step, including a demonstration that the whole approach fails, is welcome. Please keep it specific to the mathematics and code, respect the privacy of contributors and readers, and leave unrelated people out of the discussion. Thank you to anyone who takes the time to check even one line.
