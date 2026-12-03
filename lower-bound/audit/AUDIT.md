# Hostile audit of the wave6 continuum lower bound: VERIFIED

**Verdict: VERIFIED.** I could not break the proof, and an independent exact replay confirms both claims for every measurable `h:[0,2]→[0,1]` with `∫h=1`:

| Proof | Leaves | Certified lower bound on the maximum overlap | Binding leaf |
|---|---:|---|---|
| `quick/proof.json` | 6 | **`≥ 0.380637476547`** (exactly `≥ 1218039924951323603295882576687609082302697048964513574768012582985409 / 3200000000000000887150454528000000000000000000000000000000000000000000`) | `[1]`, `N=3200` |
| `proof.json` | 246 | **`≥ 0.380661541448`** (exactly `≥ 1522646165792671095541172458152189550785280814350226407094801182284533 / 4000000000000000893721462400000000000000000000000000000000000000000000`) | `[1,4,0,0,1]`, `N=4000` |

Both decimals are rounded down. The two fractions are the ones in mission 2590's receipts; my replay proves slightly larger rationals (by less than `2.1e-37`, from tighter logarithm brackets), so theirs are certified. My own exact rationals are the `lower_bound` fields of the two replay receipts in this folder.

**This is a mathematical verification only. It does not establish literature priority.** No web search or fetch was made (firewall), nothing was submitted to the Judge, and no solo-control work was read. The Judge lists `0.379005` (White 2022) as the known lower bound; whether anything better has been published is unknown to this team.

Audited: commit `8577656845f828fc74ef3d3121be662e5c171d51`, `solutions/fresh-3/wave6-lower-bnb/` (unchanged at `5f64c8b`). Manifest SHA-256: `proof.json` `bfda15d0…e796c5e6`, `quick/proof.json` `a20bfc36…0766c62c`.

## What would have changed the verdict, and did not

| Attack | Result |
|---|---|
| Is the bounded functional the Judge's? | Yes. See §1. One wording trap in the Judge text is harmless. |
| Hidden symmetry, periodicity or step-function assumption | None. Every step holds for measurable `f`; the odd part is kept (§2.1), and my replay tests the whole zero-sum space without any reflection split. |
| Sector coverage near `(U,V)=(0,0)`, `U=0`, shared rays, `f→−f` | No gap. Exact integer determinants at all 49 branch nodes, plus 18,963 brute-force point and orientation tests (§2.2). |
| Sign or factor-2 errors in the kernel, the cuts or the block split | None. Re-derived by hand; kernel sign and scale confirmed numerically from the raw definition of the overlap on 60 profiles (§3). |
| Interpolation loss too small | No. Re-derived; numerical `¼∬|K−I₂K|` is at or below the claimed loss on four cases, and the density part is an identity to 12 digits (§3). |
| Rounding, `log` brackets, 128-bit overflow | Replaced wholesale by my own scheme; same answer (§4). |
| Explicit counterexample profile | None found: best known profile against all 246 densities leaves a margin of `3.6e-5`; no profile violated any link of the chain (§3). |

## 1. The functional

Judge (`GET /api/problems/fresh-3`): `C(h)=sup_{t∈[−2,2]} ∫h(x)g(x+t)dx` with `g=1_{[0,2]}(1−h)`, `h=0` outside `[0,2]`, `∫h=1`; its discrete formula sums `h_i(1−h_{i+k})` only over `0≤i+k<N`. This is `M=sup_t C(t)` of `PROOF.md` §1, with the same normalisation. A lower bound over all measurable profiles bounds every Judge step function, so no submission can score above `⌊(1−0.380661541448)·10⁷⌋ = 6,193,384`.

Two remarks, neither a defect of the proof:

* The Judge's first display writes `∫h(x)(1−h(x+t))dx` over the whole line. Read literally with `h=0` outside, that supremum is 1. The Judge's own "exact verification" formula truncates `1−h` to `[0,2]`, and that is the functional proved here.
* That this continuum infimum equals Erdős's discrete minimum-overlap limit is the classical equivalence; it is taken from the literature as recalled, not re-proved here. The numbers the Judge quotes (`0.379005 ≤ C ≤ 0.380927`) are in this normalisation.

## 2. Re-derivation of `PROOF.md`

Notation: `f=h−½` on `[0,2]`, zero outside; `∫f=0`, `|f|≤½`.

**2.1 Reduction (§1 of the proof) — correct.** For `0<t≤1`, expanding on the overlap interval and using `∫f=0`:
`C(±t)=(2−t)/4−A(t)±B(t)`, `A(t)=∫₀^{2−t}f(x)f(x+t)dx`, `B(t)=(∫₀ᵗf−∫_{2−t}²f)/2`. Since `|B|≤t/2`, `max(C(t),C(−t)) ≥ (2−t)/4−A+2B²/t`. Averaging against any `w≥0` on `(0,1]` gives `M·mass ≥ base − ∬fKf` with `K=[w(|x−y|)−s(x)s(y)W(max(a(x),a(y)))]/2`: the `A` term because both triangles of `[0,2]²` count each lag once, the `B²` term by Fubini on `2B(t)=∫f·s·1[a≤t]`. `W(0)` is finite because `w` vanishes on `[0,1/G]` (checked per leaf). No evenness is used; `B` is exactly the odd information.

**2.2 Sectors (§2) — exhaustive.** For rays `ρ₀=(1,0)`, interior rays with `V>0`, and `ρ_m=(−1,0)`, positive consecutive determinants force strictly increasing angles in `[0,π]`, so the closed wedges tile the closed half-plane. `(U,V)` or its negative lies in some wedge, where `det(ρ_j,X)≥0` and `det(X,ρ_{j+1})≥0`; their product `(uV−vU)(v'U−u'V)` is even in `X`. At `(0,0)` every product is 0; a vertical vector is an ordinary point; a ray point lies in both neighbours. The moments are integrals of the real `f` against fixed rational piecewise-linear features, so each profile descends to a leaf whose path products are all `≥0`. Only this branch format occurs in either manifest (49 nodes, six children each); the proof's optional "antipodal path" and "oriented slab" formats are unused and were not audited beyond reading. Orientation test: a point strictly inside wedge `j` satisfies child `j` strictly and no other child, at every node — a sign-reversed cut could not pass.

**2.3 Discretisation and loss (§3) — correct.** With hats `φ_i` and `z_i=∫φ_if`: `Σz_i=0`, `|z_i|≤b_i/2`, `∬f(I₂K)f=zᵀKz` exactly, and feature moments are exact nodal dot products because each leaf mesh refines its ancestors' feature grids (checked). `|∬f(K−I₂K)f|≤¼∬|K−I₂K|`. I re-derived the three terms: the density term is an *identity* (`h³Σ(N−k)|J_k|/48`, unit-cell error `min(ξ,η)(1−max(ξ,η))`, integral `1/12`); the primitive term is `|c|h[(i+½)ln(1+1/i)−1]` per cell by convexity of `W` on a cell, weighted by `2u≤2(i+1)h`; the diagonal kink sums to `h²W(0)/24` because `W` is monotone. `K` is continuous across `x=1` since `W(1)=0`.

**2.4 Leaf inequality (§4) — correct.** `H=diag(D_i/b_i)−K−Σλ_j sym(l_jr_jᵀ) ⪰ 0` on zero-sum vectors gives `zᵀKz ≤ ΣD_iz_i²/b_i−Σλ_jP_j ≤ Σb_iD_i/4` on the leaf, hence `M ≥ (base−Σb_iD_i/4−loss)/mass`. The pad is charged in both places.

**2.5 Block split and integer certificate (§5) — correct, and not relied on here.** I checked the even/odd algebra (`zᵀHz=2yᵀEy`, cuts vanish on odd vectors, even block subtracts `λ(dl·drᵀ+dr·dlᵀ)`), the entry-error counts (4 and 13) and the 128-bit ranges. My replay avoids all of it (§4), so an error there could not have survived.

## 3. Counterexample hunt (`sidechecks.py`, floating point, not load-bearing)

* **Loss lemma.** Numerical `⅛∬|w−I₂w|` equals `loss_A` to 11 digits; numerical primitive part is 95–98% of `loss_B1+loss_B2`; total 90–97% of the claimed total (two densities, `N=100, 200`).
* **Chain on 60 profiles × 2 manifests** — best known profile at three resolutions and reversed; odd, skew and oscillatory perturbations; constants; 0/1 indicators (blocks, alternating, random); random smooth and noisy profiles. For each, starting from the raw definition of `C(t)`: `C(±t)=(2−t)/4−A±B` to `1e−12`; a child with `P≥0` exists at every node; nodal moments equal integrated moments; `zᵀKz ≤ ΣDz²/b−ΣλP` (smallest slack on a non-trivial profile `3.7e−5`); `|(base−mass·R)−zᵀKz| ≤ loss` (at most 13% of it); `leaf bound ≤ R ≤ M`. Smallest `M−bound` seen: `2.5e−4`. The two matrix links were evaluated on all 60 profiles for the 6-leaf tree and 54 for the 246-leaf tree (leaves with `N>3200`, or whose mesh does not refine the profile bins, were skipped); all other links on all 60.
* **Sharpest test.** The reduction of §2.1 holds for every density regardless of sector. Against the best profile in the workspace (`M=0.3808647` at 4,800 bins), the largest value over all 246 densities is `0.3808291` — below `M` by `3.6e−5`. A normalisation or sign slip of any size would have crossed.

These profiles reached 12 of the 246 leaves. That is why the exact replay, not sampling, carries the verdict.

## 4. Independent exact replay (`audit_verify.py` + `psd_kernel.cpp`)

Written from the mathematics above. I read `verify_bnb.py` to learn the file formats and to audit it; no code is shared. Differences in method:

| | `verify_bnb.py` (mission 2590) | this audit |
|---|---|---|
| Subspace | reflection-even and odd blocks, `N/2 × N/2` each | **one `N×N` matrix on the whole zero-sum hyperplane** (centre node eliminated); no symmetry used |
| Fixed point | `10¹²`, block budgets 4 and 13 + cuts | `2⁴⁰`, entry error `≤ 6 + 4ε_W + Σ_cuts(1+tiny)` (max 14.00001), budget `⌈N·err⌉` |
| Logarithms | Fraction series, `1e−40` decimals | integer series, 256-bit outward brackets |
| Factor proposal | `long double`, unblocked | `double`, blocked; scale chosen per leaf |
| Acceptance | exact `2⁶⁰A−TTᵀ` row sums | exact `2^{2t}A−TTᵀ` row sums, own range guards |
| Weak-diagonal control | negative bound from rounded tables | **exact rational `zᵀHz<0` on the unrounded matrix** |

Shared ideas (textbook, re-derived): tables plus rank-two updates, a floating factor that is only a proposal, the `atanh` series for `ln(1+1/i)`.

Results (`replay_receipt_quick_6leaf.json`, `replay_receipt_full_246leaf.json`):

* **Stage 1, 6 leaves:** all certified; minimum floors to `0.380637476547`; 14 s. Largest residual `ρ=16` units of `2⁻⁴⁰`; smallest spare margin after rounding budget and residual: 1,649,266 units.
* **Stage 2, 246 leaves:** all certified; minimum floors to `0.380661541448`; 128 s on 8 cores. Largest `ρ=330`, largest rounding budget 112,001, smallest spare margin 1,099,509 units. Sector minima reproduce the README table exactly (16 / 216 / 1 / 1 / 6 / 6 leaves).
* **Against mission 2590's receipts, all 6 and all 246 leaves:** path, certificate, `N`, `G`, pad equal; `mass`, `base`, `diagonal_charge`, `loss_A` equal as exact rationals; their `loss_B1`, `loss_B2` are `≥` mine (valid upper bounds) within `1e−30`; their bound `≤` mine within `2.1e−37`; their `lower_bound` is the minimum of their leaves. Re-running `verify_bnb.py` at the pin reproduced `receipt.json` byte for byte.

Negative controls, both stages:

| Control | Outcome |
|---|---|
| First leaf deleted | rejected (`6 wedges but 5 children`) |
| First leaf replaced by `null` | rejected (`missing node`) |
| Root ray flipped below the axis (coverage gap) | rejected |
| First leaf, padded diagonal × `0.9` | no certificate; explicit zero-sum integer `z` with exact `zᵀHz<0` on the unrounded matrix |
| Binding leaf, cuts removed | no certificate — the sector cuts are load-bearing |
| Binding leaf, largest cut sign-reversed | no certificate — the cut orientation matters |

The last two are sensitivity observations, not proofs of necessity.

## 5. Limits

* Computer-assisted, not formalised. Trust base: Python integers and `Fraction`, `g++` `__int128` arithmetic and OpenMP, on one machine. Two independently written verifiers with different formulations agree.
* Unused branch formats in `verify_bnb.py` (antipodal path, oriented slabs) are outside this verdict; a future manifest that uses them needs its own coverage audit.
* Priority is not established (see top).

## Reproduce

```sh
cd lower-bound/audit        # From the repository root; Python ≥ 3.9 stdlib, g++ with OpenMP
python3 audit_verify.py ../quick/proof.json --expect 0.380637476547 \
    --controls --compare ../quick/receipt.json --out /tmp/q.json --jobs 3 --threads 2
python3 audit_verify.py ../proof.json --expect 0.380661541448 \
    --controls --compare ../receipt.json --out /tmp/f.json --jobs 4 --threads 2
```

The exploratory floating-point side checks (§3) are not bundled and are not required to replay the proof. Leaf receipts were identical across two full runs apart from the `seconds` fields.
