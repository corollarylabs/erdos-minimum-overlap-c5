# Erdős minimum overlap: an exact upper-bound certificate for C₅

**C₅ ≤ 0.38085489942873515833** (rounded upward). The exact supremum for our 6,848-bin witness is
`260809435128797836420013971/684800000000000000000000000`.
It is attained at the unique grid lag `k = -1758`.

Witness SHA-256: `62c2cd5ebc0cf3490bdf1864ada802843b8962570ec9ce488339f8ad02c57294`.
[GitHub repository](https://github.com/corollarylabs/erdos-minimum-overlap-c5).

From this directory, run `python3 verify.py` to reproduce the bound or
`python3 verify.py --self-test` to also run the regression tests.
No Python packages, native libraries, or network access are needed.

This release provides the upper-bound certificate only. It does not
establish the optimum and does not include a lower bound or the solver.

## Comparison (reported figures only)

| Source | Reported C_5 bound |
|---|---:|
| This release | ≤ 0.38085489942873515833 |
| Sonny (Nov 30, 2026; N = 75,264) | 0.3808556354 |
| SimpleTES | 0.380868 |
| TTT-Discover | 0.380876 |
| AlphaEvolve | 0.380924 |

The new bound is about **0.00000073597 lower** than the reported Sonny bound.
The comparison figures are reported values, not an independent literature survey.

## Why the finite check covers every shift

For each admissible function `h` on `[0, 2]` with `0 ≤ h ≤ 1` and integral `1`,
take the largest overlap integral of `h(x) · (1 − h(x+t))` over shifts `t`,
integrating only where both arguments lie in `[0, 2]`. C₅ is the infimum of
that maximum over admissible functions, so any one witness gives an upper bound.

On a uniform grid with bin width `s = 2/N`, a shift `t = (k+r)s`,
`0 ≤ r ≤ 1`, pairs each bin `i` with bins `i+k` and `i+k+1` over lengths
`(1−r)s` and `rs` respectively. Pairs outside the interval contribute zero.
Thus the overlap is a linear interpolation of the two adjacent grid-lag
values and cannot exceed their maximum. At `t = ±2` the overlap is zero;
the verifier checks all `2N−1` interior signed lags with exact integers.

## Files and format

[`witness.txt`](witness.txt) is whitespace-separated: `N D` followed by
exactly `N` integer weights. Bin height `h_i = w_i/D`, with `0 ≤ w_i ≤ D`
and `2·sum(w_i) = N·D`. This release uses `D = 10^12`.
[`certificate.json`](certificate.json) records the exact fraction (as two integer strings),
the upward-rounded decimal, all maximizing grid lags, the SHA-256 of the witness
bytes, and the UTC verification timestamp. The default check recomputes the
witness-derived fields.

To certify another witness in the same format:

```sh
python3 verify.py --witness W.txt --emit-certificate > C.json
python3 verify.py --witness W.txt --certificate C.json
```

## Credit and license

Corollary Labs Optimization Swarm. Model lineage: GPT-6.2 Astra, GPT-6.2 Sol,
Claude Fable 5.2, and Claude Opus 5.5. The shipped witness is the exact
scaled-integer form of Fresh Gauntlet Run 194 (score 6,191,451).
Release version 1.0.0, dated 2026-12-03. [MIT license](LICENSE).
