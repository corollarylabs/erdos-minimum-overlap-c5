# Oriented-slab manifests

Use `{"anchor": [...], "tree": ...}`. Each branch is
`{"form": [...], "slopes": [...], "children": [...]}`; leaves are still
`{"cert": "relative/path", "N": 600, "pad": "0"}`. The anchor and every form
are rational-string values on the *same* uniform grid `i/G`, `i=0,...,G`.
Interpolate linearly and reflect evenly about 1 onto `[0,2]`. Each leaf mesh
must refine this grid as well as its certificate grid. Slopes are one or
more strictly increasing rational strings; `k` slopes require `k+1` children.
The legacy plane/wedge and antipodal-path formats are unchanged.

For any nodal vector `z`, choose a single sign of `z` so that `A=anchor·z≥0`.
Start with `pos=[anchor]`. At a branch put `B=form·z`. Child `j` (0-based)
appends these forms, in order:

1. `form − slopes[j−1] anchor` if `j>0` (lower bound on `B`);
2. `slopes[j] anchor − form` if `j<k` (upper bound on `B`).

The ordered thresholds `slopes[j] A` cover the line with closed slabs. If
`A=0`, use the bottom slab for `B<0`, the top slab for `B>0`, and any slab
for `B=0`. This does not assume that `f` or `z` had a predetermined sign.
Along a covering path all evaluations of `pos` are nonnegative after the
single orientation. Thus `(pos[i]·z)(pos[j]·z)≥0` in the original sign too.

A leaf lists one `cut index multiplier` row per pair: loop `j` from 1 to
`len(pos)−1`, and within it loop `i` from 0 to `j−1`. Include zero multipliers
and every redundant or zero product. Each pair uses the existing rank-2
cut with `a=pos[j]`, `b=pos[i]` and rays `(1,0),(0,1)`. In the reflection-even
zero-sum basis `z=(y_0,...,y_{L−1},−2 sum(y),y_{L−1},...,y_0)`, write
`dF_i=F_i−F_L`. For a multiplier `λ` subtract
`λ(dpos[i] dpos[j]^T + dpos[j] dpos[i]^T)` from the even block (whose
quadratic form is half the full one). The odd block is unaffected.

`--controls` tests missing-leaf rejection and weakens the first leaf's
*padded* diagonal, keeping its shift weights and cuts unchanged. It requires
an integer vector whose quadratic form has a strictly negative exact upper
bound including data rounding. A floating-point failure alone is not
evidence. The default replacement is `0·D`; use
`--control-diagonal-scale RATIONAL` to choose another factor in `[0,1)`, or
`--skip-diagonal-control` if this check is inapplicable to the first leaf.
