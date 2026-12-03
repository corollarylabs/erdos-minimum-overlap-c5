# A continuum lower bound by conditional shift averages

**Claim.** Every Lebesgue-measurable `h:[0,2]→[0,1]` with `∫h=1` has maximum aperiodic overlap at least the rational `lower_bound` in `receipt.json`. In particular the infimum over all such profiles also has this lower bound. `verify_bnb.py` recomputes that number from `proof.json` and the leaf certificates, not from the saved receipt. The decimal headline is rounded **down**. This is a computer-assisted proof, not a proof-assistant formalization.

## 1. What is bounded

Put `I=[0,2]`, `g=(1-h)1_I`, and `f=h-1/2` on `I`. Extend `h,g,f` by zero outside `I`. Write `C(t)=∫h(x)g(x+t)dx`, `M=sup_t C(t)`. We have `∫f=0` and `|f|≤1/2`. For `0<t≤1` define

```
A(t)=∫₀^{2-t} f(x)f(x+t)dx,   B(t)=(∫₀ᵗ f(x)dx − ∫_{2-t}² f(x)dx)/2.
```

Expanding the overlap on `[0,2-t]` gives `C(±t)=(2-t)/4−A(t)±B(t)`. Both endpoint integrals in `B` have magnitude at most `t/2`, so `|B|≥2B²/t`. Thus `M≥(2-t)/4−A(t)+2B(t)²/t`. This keeps the odd part of the profile; we have **not** replaced `h` by its reflection average.

In a given region of profile space, choose a nonnegative continuous piecewise-linear shift density `w`, supported in `[0,1]`, zero on the first knot interval and at `1`. A different region can use a different density. Set `a(x)=min(x,2-x)`, `s(x)=1` for `x<1` and `−1` for `x>1` (immaterial at `1`), `W(u)=∫ᵤ¹ w(t)/t dt`. Using `2B(t)=∫ f(x)s(x)1[a(x)≤t]dx`, integration and Fubini give

```
M·mass ≥ base − ∬ f(x)K(x,y)f(y) dx dy,
mass = ∫₀¹ w(t)dt > 0,    base = ∫₀¹ w(t)(2−t)/4 dt,
K(x,y) = [w(|x−y|) − s(x)s(y)W(max(a(x),a(y)))]/2.
```

Here `∫w A = (1/2)∬w(|x−y|)f(x)f(y)` by symmetry of the two triangles. The integral of the `B²` term factors as asserted by Fubini. All integrals converge absolutely.

## 2. Exhaustive branches on actual linear moments

Each plane consists of two rational piecewise-linear features `a,b` specified by their left-half knot values and extended evenly about `x=1`. Write `U=∫af`, `V=∫bf` (these are unrelated to the boundary-distance `a(x)` above). Rays `r_j=(u_j,v_j)` run from `(1,0)` to the implicit endpoint `(-1,0)` in the closed upper half-plane. Except for the endpoints all heights are positive. Strict positivity of consecutive determinants certifies strict angular ordering and widths less than π. Each consecutive pair has a child; there is **no** untested last sector. For the sector from `(u,v)` to `(u',v')` the valid inequality is

```
P(f) = (u V − v U) (v' U − u' V) ≥ 0.
```

Indeed orient the vector `(U,V)` or its negative into the closed upper half-plane. It lies in at least one consecutive sector, where both determinants in this product have the same sign (zero allowed). The product is unchanged if the vector is reversed. If `U=V=0` all products are zero. This is an exhaustive union of closed sets, including the vertical direction where division by `U` would be invalid. Sector endpoints can be assigned to either adjacent child. Induction down the tree proves that **every** measurable profile belongs to a terminal leaf satisfying all its path inequalities.

The verifier also supports an antipodal path branch: for a list of actual linear moments `m_0,...,m_k=−m_0`, at least one consecutive product is nonpositive, since a sequence of nonzero numbers with positive consecutive products has constant sign. The leaf inequality for child `j` is `P=−m_j m_{j+1}≥0`. The last functional must be the exact negative of the first, knot by knot. An optional oriented-slab input format for additional search experiments is specified in `ORIENTED_SLABS.md`; it is not needed for an angular manifest.

Critically, all these functionals are **linear** in the actual `f`, not directions extracted from an unknown SDP covariance. Numerical covariance matrices are used only to *choose* knot values that are then fixed as rationals.

## 3. The continuum error budget

For a leaf let `N=2L`, `h_m=1/L` be its uniform spacing, `φ_i` the nodal PL hats on `I`, `b_i=∫φ_i` (spacing indoors, half-spacing at the endpoints), `z_i=∫φ_i f`. Then `Σz_i=0`, `|z_i|≤b_i/2`. Since the mesh refines **all ancestor feature grids**, every feature moment is exactly the dot product of its node samples with `z`. This remains true for arbitrarily oscillatory measurable `f`.

Writing `K_ij=K(i h_m,j h_m)`, the integral with its bilinear interpolant is exactly `zᵀKz`. The excess of the true quadratic integral over it is at most `loss=¼∬|K−I₂K|` with the right-hand side replaced by the following upper bound. Write `d=h_m`; both the `w` and `W` terms have factor `1/8` (kernel half times profile box quarter).

* **Density term.** At a knot lag `k d` with derivative jump `J_k` there are `N-k` cells on each diagonal `±k`. This includes the jump to the zero extension at lag 1; there is none at 0. In local unit-cell coordinates the non-affine part is `d J_k (ξ−η)_+` up to reflection and sign. Bilinear interpolation replaces the positive part by `ξ(1−η)`. Its absolute error integrates to `1/12`, by integrating `min(ξ,η)(1−max(ξ,η))`. Hence `loss_A = d³ Σ_k (N−k)|J_k|/48`.
* **Primitive term away from the diagonal kink.** Reflect each of the four unit quadrants onto `[0,1]²`; the sign is constant except at boundaries where `W(1)=0`. Let `U_d` interpolate `W` linearly. The density of `max(a,b)` is `2u` on the unit square. For cell `i`, `w=mt+c`, `W''=c/t²` has one sign, and direct integration gives `∫cell |W−U_d| = |c| d [(i+½)log(1+1/i)−1]`. At `i=0` the density is zero there and `W` constant. Bound `2u` by `2(i+1)d`; all four quadrants including their diagonal cells, with factor `1/8`, contribute at most `loss_B1=Σ_i (i+1)d² |c_i|[(i+½)log(1+1/i)−1]`.
* **Diagonal kink.** Only diagonal cells have `U_d(max(a,b))` different from its bilinear interpolant; the integral of the absolute difference per cell is `d² |ΔU_d|/12` by the same unit-square calculation. Summing all four copies, `U_d` is nonincreasing from `W(0)` to 0, so `loss_B2=d² W(0)/24`.

The upper bound used is `loss_A+loss_B1+loss_B2`. Logarithms are bracketed by positive series: for `x=1/(2i+1)`, `log(1+1/i)=2(x+x³/3+...)`. The omitted positive tail is bounded by its first term divided by `1−x²`; the resulting interval is rounded *out* to decimal rationals. The sign of `c` is respected in integrating `W`; the upper endpoint is used for each loss. No library logarithm is trusted.

## 4. A leaf certificate

Write the nonnegative path products as `P_j=(l_jᵀ z)(r_jᵀ z)`. The certificate supplies nonnegative rational multipliers `λ_j`, a nonnegative reflected PL diagonal `D` and its own `w`. The verifier tests, on the entire zero-sum subspace,

```
H = diag(D_i/b_i) − K − Σ_j λ_j (l_j r_jᵀ + r_j l_jᵀ)/2  ⪰ 0.
```

This matrix does **not** require `P_j≥0` to be positive semidefinite. That fact is used afterwards, only on this leaf: `zᵀKz ≤ Σ D_i z_i²/b_i − Σ λ_j P_j ≤ Σ b_i D_i/4`. Consequently every profile on this leaf satisfies

```
M ≥ (base − Σ_i b_i D_i/4 − loss_A − loss_B1 − loss_B2)/mass.
```

Any uniform `pad` in the manifest is charged in the diagonal cost as well as in the matrix. All scalar arithmetic here is exact rational, and the mass is checked positive.

## 5. Exact matrix proof

`H` commutes with reflection `i↦N−i`. Odd and even parts of any zero-sum vector have zero cross term. Parameterize the odd part by `z_i=y_i, z_{N−i}=−y_i, z_L=0`, the even zero-sum part by `z_i=z_{N−i}=y_i, z_L=−2Σ y_i`, `i<L`. In either case `zᵀHz=2yᵀEy`. Before path updates the two blocks are respectively

```
E^o_ij = H_ij − H_{i,N−j},
E^e_ij = H_ij + H_{i,N−j} − 2H_{i,L} − 2H_{L,j} + 2H_LL.
```

An even feature vanishes on every odd vector. On the even block a path product subtracts `λ[(l_i−l_L)(r_j−r_L)+(r_i−r_L)(l_j−l_L)]`. Both blocks are tested; there is no profile symmetry hypothesis.

Take `S=10¹²`. Round `S w/2`, `S W/2` (midpoint of brackets) and `S D_i/b_i` to nearest integers. Each unbranched matrix entry is within `1.5+10⁻⁶` units; coefficient sums 2 and 8 give budgets 4 and 13 per block entry. For each rank-two update set `p_i=10⁶ λ(l_i−l_L)`, `q_i=10⁶(r_i−r_L)`. Encode each vector by dyadic nearest rounding. Given exact max errors `e_p,e_q`, the error on a nearest-integer symmetric update entry is at most `2(max|p|e_q+max|q|e_p+e_p e_q)+1/2`. Errors add across the cuts. The spectral perturbation is at most `budget=ceil(L × entry_error)` by the absolute row-sum bound.

From each rounded integer block subtract **a shift directly on that block's diagonal**, `shift=budget+1024`. For this shifted matrix `A`, floating-point Cholesky merely proposes an integer triangular `T`. The acceptance step computes every entry of `E_r=2⁶⁰ A−TTᵀ` in signed 128-bit arithmetic. Range guards enforce `|A_ij|<2⁶⁰`, `|T_ij|<2⁵⁶`, `L≤4096`, so every dot-product partial sum is smaller than `2¹²⁴` in magnitude, the residual smaller than `2¹²⁵`. The code also guards the construction of `A` and dyadic products (factors at most `2⁶¹`, pair sum at most `2¹²³`). It sums outward-rounded absolute residuals in unsigned 128-bit integers. Thus `A⪰−ρI`, with `ρ` an exact upper integer bound on the maximum absolute residual row sum divided by `2⁶⁰`. Acceptance requires `shift−ρ−budget≥0`, proving the **unrounded** block positive semidefinite. A floating-point pivot, a convergence flag, a small norm from the optimizer or the stored receipt is never evidence of positivity.

The verifier takes the minimum of the rational bounds of **all** leaves and compares that minimum strictly to the target. This proves a uniform bound on the infimum, not merely a collection of pointwise strict inequalities with potentially vanishing margins. ∎

## Controls and limits

`--controls` deletes a required child and separately replaces it by null; both incomplete trees must be rejected. It also weakens the actual first leaf's diagonal and exhibits a strictly negative upper bound on a rational quadratic-form witness, accounting for all rounding errors. `test_verify_bnb.py` exercises sign conventions and the block update on small inputs. Neither these tests nor tests on finitely many profiles replace the full exact replay. The verification base is the mathematical reductions above, Python integer/Fraction arithmetic and the embedded C++ integer kernel. The result is a **lower** bound, not a construction or a Judge submission.
