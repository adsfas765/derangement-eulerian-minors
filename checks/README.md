# Reproducing the checks

[Overview](../README.md) / [Corrections](../Review.md) / [Gamma manuscript](../gamma/README.md) / [Certificate manuscript](../certificate/README.md)

All commands below start at the repository root. Use ordinary CPython 3.10 or later with its standard library. The reference run used CPython 3.12. The checks need no package installation, network access, credentials, external archive or precomputed witness file. Inspect the programs before execution. The isolated flags reduce environmental dependencies. They do not create a security sandbox.

```sh
python -I -B -S verify.py hash
python -I -B -S verify.py quick
python -I -B -S verify.py gamma
python -I -B -S verify.py backup
python -I -B -S verify.py rebuild
python -I -B -S verify.py cross
```

On a system where the Python 3 command is `python3`, use that name instead. Leave assertions enabled. The [runner](../verify.py) checks the listed digests first, starts each selected script in a separate interpreter with the working directory set to `checks`, and stops at the first nonzero exit. The group names and the order of execution are defined in `GROUPS`. Without an argument the runner selects `quick`.

| Mode | Programs | Purpose |
| --- | ---: | --- |
| `hash` | 0 | Verify every entry in [SHA256SUMS.txt](../SHA256SUMS.txt). Its own digest is excluded. |
| `strict` | 0 | Additionally reject unlisted files in a clean extract. The root Git administration directory is ignored. |
| `quick` | 6 | Rational corrections, mixed shifts, marking, boundary deletions, Wronskians and two failed generalizations. |
| `gamma` | 11 | Optional scalar and interval checks, phase tests and a supplementary estimate. |
| `backup` | 5 | Finite computations used by the alternate certificate argument. |
| `rebuild` | 1 | Generate the integer witnesses and test them again with a separate implementation. |
| `cross` | 12 | Auxiliary algebra, geometry, interval, integer and contiguous-minor checks. |
| `all` | 35 | Run the five computation groups above, including the slower reconstructions. |

For an unmodified copy, run `python -I -B -S verify.py strict` and `python -I -B -S verify.py all`. Digests refer to exact bytes with LF line endings. Automatic line-ending conversion, an edit or a new file may cause an inventory failure. Use a fresh download of the same revision to resolve a discrepancy. A digest list supplied with a copy cannot establish its provenance.

## Finite inputs to the certificate argument

The five scripts in `backup` are the finite portion of this version. Each should finish without an assertion failure. Terminating decimals in the manuscripts denote rational numbers. A short printed decimal can be a rounded bound. Inspect the actual inequality in the source.

| Manuscript location | Computation | Reference result |
| --- | --- | --- |
| Appendix A | [Cusp and derivative estimates](Main/cusp.py) | [244 leaves over the closed interval](Main/cusp.txt) |
| Appendix C | [Near integral and angle bounds](D/near_check.py) | [108 middle regions and a total at most 0.247545](D/near_check.txt) |
| Appendix D | [Lambert and cutoff estimates](C/check_lambert.py) | [Scalar inequalities and independent evaluations](C/check_lambert.txt) |
| Appendix E | [Right-hand poles](Main/right.py) | [Total at most 0.172841](Main/right.txt) |
| Appendix F | [Integer certificates](Main/eight.py) | [Eight layers, cutoffs and row counts](Main/eight.txt) |

The lettered program folders are historical groupings. Use the table to map them to the actual appendix. In particular, [the second middle estimate](C/audit_medium.py) uses a different bound. The distinction between its 108- and 216-region calculations is explained in [Review.md](../Review.md).

### Testing the integer vectors without trusting their construction

[recompute.py](recompute.py) takes the vectors proposed by [eight.py](Main/eight.py) in memory, tests their domains and sizes, and rebuilds the matrix from the original derangement recurrence. It checks the low rows by direct permutation enumeration and compares 369 translated rows with the shifted recurrence. The two tests then use all required indices. One clears denominators in the unrounded expression. The other uses the integer grid and subtracts the error allowance.

[Reference output](recompute.txt) gives the per-layer floors, scaling factors and locations. The global minimum of the raw values is attained at `(d,t,m) = (8,8,9)`. The minimum after the grid deduction is at `(8,8,30)`. The checker compares integers before truncating its printed diagnostics. It also checks the eight tail constants. The passage from those constants to infinitely many rows is a separate argument in [Appendix F](../certificate/10-eight.md).

The [bordering check](Audit3/eight_border.py) also constructs a different set of proposals. The [unrounded check](Audit3/unrounded.py) uses a separate calculation of the matrix entries. See the [bordering output](Audit3/eight_border.txt) and [unrounded output](Audit3/unrounded.txt). The supporting module [eight_independent.py](Audit3/eight_independent.py) is imported for selected routines. Its slower standalone experiment is outside the 35 commands.

## Supporting tests

- The Gamma checkers test portions of the bounds in Appendices A through E. The [seam calculation](Gamma/check_seam.py) uses a lower cosine enclosure in the lower bound. The [second calculation](GammaB/check_seam.py) provides a comparison. [Two seven-row tables](GammaD/tables.txt) supply the numerical rows from Appendix D to [the rational checker](GammaD/check_gamma.py) and [a decimal diagnostic](GammaD/secondary_check.py). The latter is only a numerical comparison.
- The [scalar checks](check_constants.py) concern the corrections and the later boundary note. See [their output](check_constants.txt). They do not prove a uniform statement for real parameters. [The mixed-difference tests](Main/mixed.py) include the single-row counterexample.
- [Position weights](../notes/Marking.md), [Wronskians](../notes/Wronskian.md), [phases](../notes/Transfer.md) and [the five-interval estimate](../notes/Center.md) each link to their tests. The [prefix reconstruction](Main/rebuild.py) uses [reference digests](kit/prefix.tsv) and recomputes determinants. Its 2,144 comparisons establish only a finite range. [Two negative minors](Main/failures.txt) refer to auxiliary matrices.
- Additional outputs are collected in [one transcript](Additional_outputs.txt), grouped by command. Together with the individual text files, this supplies reference output for every selected script. No test uses that transcript as a premise. Printed diagnostics may vary between interpreter versions. The success criteria are the assertions and exit status.

The included code tests finite statements. It cannot certify that the hypotheses in a manuscript hold, that intervals were chosen for the correct mathematical quantity, that a limit is uniform or that a formula was transcribed correctly. A reader looking for a counterexample should derive the relevant expression directly from the definitions before comparing it with the implementation.
