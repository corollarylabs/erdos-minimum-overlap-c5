# Every balanced measurable profile has maximum overlap at least 0.380661541448

**`C₅ ≥ 0.380661541448`**, rounded down from an exact rational. This exceeds `0.3806350` by more than **0.000026541448** and improves an earlier single-density certificate (`0.380627207347`) by more than `0.00003433410`. See the [independent audit](audit/AUDIT.md) for a second exact replay. This proof does not establish literature priority.

The change is to **choose the shift average after measuring the profile**. Two moments put a profile into one of six initial sectors. Hard sectors are split again. All 246 terminal regions have their own density and an exact continuum certificate. The partition changes the proof, not the admissible profiles: odd, asymmetric and arbitrarily oscillatory measurable profiles remain covered.

## Replay the proof

From this directory, with Python 3.10+ and g++ with OpenMP:

```sh
OMP_NUM_THREADS=8 python3 verify_bnb.py proof.json --jobs 4 --controls \
    --control-diagonal-scale .9 --receipt /tmp/overlap-receipt.json
cmp receipt.json /tmp/overlap-receipt.json
```

The complete run took **101 seconds** on the original eight-core replay machine. `--jobs 1` checks the same leaves sequentially. No solver, scientific Python packages, downloads, hidden inputs or saved Cholesky factors are required. The verifier reads only the manifest and its relative certificate files, builds its embedded C++ kernel, and recomputes the bound. The exact minimum is

```
1522646165792671095541172458152189550785280814350226407094801182284533
/ 4000000000000000893721462400000000000000000000000000000000000000000000
```

For a shorter independent entry point, the **six-leaf** proof alone gives **`C₅ ≥ 0.380637476547`**, already above the benchmark:

```sh
OMP_NUM_THREADS=8 python3 verify_bnb.py quick/proof.json --target .3806350 --controls --jobs 3
```

[Proof](PROOF.md) gives the reduction for measurable functions, exact coverage, interpolation budget and integer PSD argument. [Receipt](receipt.json) gives exact mass, baseline, diagonal charge, loss terms, residual row-sum bounds and final rational for **every leaf**. The biggest residual bound was 30 integer units, against 1,024 units reserved after table rounding. Controls rejected deleted and null leaves, and found an exact negative quadratic witness upon scaling the first leaf's diagonal by `9/10`.

## Where the proof is tight

For root moments `(U,V)`, the sectors are listed in projective order from ray `(1,0)`. Equivalently `V/U` starts at 0, increases to `+∞`, then runs from `−∞` back to 0. Vertical directions and zero moments are explicitly covered without division. Numbers below are truncated lower bounds **within** the sectors.

| Sector | Slope interval (up to shared endpoints) | Terminal leaves | Sector lower bound |
|---:|---|---:|---:|
| 0 | `[0, 1/2]` | 16 | 0.380661708450 |
| **1** | **`[1/2, 2]`** | **216** | **0.380661541448** |
| 2 | `[2, +∞]` | 1 | 0.381835637487 |
| 3 | `[−∞, −2]` | 1 | 0.380704716791 |
| 4 | `[−2, −1/2]` | 6 | 0.380662422659 |
| 5 | `[−1/2, 0]` | 6 | 0.380661557369 |

Sector 1 needed 216 of 246 leaves and up to eight successive splits. The binding leaf is `1/4/0/0/1`, mesh `N=4000`. Greedily splitting just where a relaxed covariance has its largest variance was less effective than testing oscillatory Fourier moments. The selected search used 190 certificates at `G=50`, 54 at `G=100` and two at `G=200`; verification meshes range from 400 to 8,000. **The fine mesh interpolates the kernel, not the unknown function.**

The previous mixture ruled out any single shift average above about `0.380677935`. This result is below that ceiling; it does not disprove it. The new proof is not bound by that argument because a mixture that defeats one density need not defeat the density selected separately in each region.

## Secondary checks

```sh
python3 test_verify_bnb.py
```

These unit tests check the verifier on small inputs. The proof covers **all** 246 leaves by exact determinants and integer matrix checks, not sampling. This release includes the proof and replay tools, not the numerical search code.
