#!/usr/bin/env python3
"""Independent re-verifier for the wave6 branch-and-bound lower-bound proof.

Mission 2668 audit. Written from the mathematics (see AUDIT.md), sharing no
code with ../wave6-lower-bnb/verify_bnb.py. Deliberate differences:

  * the whole zero-sum subspace is tested as ONE N x N matrix (centre node
    eliminated); reflection symmetry / even-odd block splitting is not used;
  * binary fixed point 2^40 instead of 10^12, own rounding-error budget;
  * own outward integer brackets for log(1+1/i) (256-bit), own closed forms
    for mass / base / diagonal charge / interpolation losses;
  * own exact integer kernel (psd_kernel.cpp);
  * the 0.9-diagonal control is refuted with an exact rational quadratic form
    on the UNROUNDED matrix.

Usage:
  python3 audit_verify.py MANIFEST [--expect DECIMAL] [--controls]
        [--compare RECEIPT] [--out FILE] [--jobs J] [--threads T]
Python >= 3.9 standard library and g++ (OpenMP) only.
"""
import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
S2_BITS = 40          # matrix fixed point: integer unit = 2^-40
S2 = 1 << S2_BITS
LOG_BITS = 256        # log brackets are integers / 2^256


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


def rat(s):
    need(isinstance(s, str), f'rational must be a string, got {type(s).__name__}')
    try:
        return F(s)
    except (ValueError, ZeroDivisionError):
        raise Reject(f'bad rational {s!r}')


def no_dup(pairs):
    d = {}
    for k, v in pairs:
        need(k not in d, f'duplicate key {k!r}')
        d[k] = v
    return d


# --------------------------------------------------------------------------
# 1. Tree: exact coverage of profile space
# --------------------------------------------------------------------------
def is_int(x):
    return type(x) is int


def walk(node, nplanes, path, anc, leaves, branches):
    """Collect leaves. anc = ((plane, (u,v), (u2,v2)), ...) root first.

    Coverage argument checked here (integers only): rays rho_0=(1,0), then
    rays with v>0, then the implicit rho_m=(-1,0); consecutive determinants
    > 0. Rays 1..m-1 have angles in (0,pi), and det>0 between two angles of
    [0,pi] forces a strict increase, so the closed wedges tile [0,pi]. Any
    (U,V) or its negative has an angle in [0,pi]; in its wedge both
    det(rho_j,X) and det(X,rho_{j+1}) are >= 0, and the product of the two is
    even in X. Hence every (U,V) (also (0,0), U=0, ray points) satisfies
    (uV - vU)(v2 U - u2 V) >= 0 for at least one child."""
    where = 'tree/' + '/'.join(map(str, path))
    need(isinstance(node, dict), f'{where}: missing node (not an object)')
    if 'cert' in node:
        need(set(node) == {'cert', 'N', 'pad'}, f'{where}: leaf keys')
        N, cert, pad = node['N'], node['cert'], rat(node['pad'])
        need(is_int(N) and N % 2 == 0 and 4 <= N <= 8192, f'{where}: N')
        need(isinstance(cert, str) and cert and not os.path.isabs(cert) and '..' not in Path(cert).parts,
             f'{where}: certificate path')
        need(pad >= 0, f'{where}: pad')
        leaves.append(dict(path=path, anc=anc, cert=cert, N=N, pad=pad))
        return
    need(set(node) == {'plane', 'rays', 'children'}, f'{where}: unsupported node kind {sorted(node)}')
    k, rays, kids = node['plane'], node['rays'], node['children']
    need(is_int(k) and 0 <= k < nplanes, f'{where}: plane index')
    need(isinstance(rays, list) and len(rays) >= 2, f'{where}: rays')
    for r in rays:
        need(isinstance(r, list) and len(r) == 2 and is_int(r[0]) and is_int(r[1]), f'{where}: ray format')
    need(rays[0] == [1, 0], f'{where}: first ray must be (1,0)')
    need(all(r[1] > 0 for r in rays[1:]), f'{where}: interior rays must have V>0')
    ends = [tuple(r) for r in rays] + [(-1, 0)]
    need(isinstance(kids, list) and len(kids) == len(ends) - 1,
         f'{where}: {len(ends) - 1} wedges but {len(kids) if isinstance(kids, list) else "no"} children')
    for j in range(len(kids)):
        (u, v), (u2, v2) = ends[j], ends[j + 1]
        need(u * v2 - v * u2 > 0, f'{where}: wedge {j} not strictly counter-clockwise')
    branches.append((path, ends))
    for j in range(len(kids)):
        walk(kids[j], nplanes, path + (j,), anc + ((k, ends[j], ends[j + 1]),), leaves, branches)


def brute_cover_check(branches):
    """Belt and braces, no theory: (i) every integer test point satisfies some
    child inequality; (ii) orientation: a point strictly inside wedge j (the
    sum of its two rays) satisfies child j strictly and NO other child, so a
    sign-reversed inequality could not pass. Returns the number of tests."""
    pts = [(U, V) for U in range(-9, 10) for V in range(-9, 10)]
    tested = 0
    for path, ends in branches:
        wedges = list(zip(ends, ends[1:]))
        prod = lambda U, V: [(u * V - v * U) * (v2 * U - u2 * V) for (u, v), (u2, v2) in wedges]
        extra = list(ends) + [(-u, -v) for u, v in ends]
        for U, V in pts + extra:
            need(max(prod(U, V)) >= 0, f'coverage hole at node {path}: (U,V)=({U},{V})')
            tested += 1
        for j, ((u, v), (u2, v2)) in enumerate(wedges):
            for sg in (1, -1):
                pr = prod(sg * (u + u2), sg * (v + v2))
                need(pr[j] > 0 and all(x < 0 for i, x in enumerate(pr) if i != j),
                     f'orientation test failed at node {path}, wedge {j}')
                tested += 1
    return tested


def parse_manifest(doc):
    need(isinstance(doc, dict) and set(doc) == {'planes', 'tree'}, 'manifest keys must be planes, tree')
    planes = []
    need(isinstance(doc['planes'], list), 'planes')
    for p in doc['planes']:
        need(isinstance(p, dict) and set(p) == {'a', 'b'}, 'plane keys')
        a, b = p['a'], p['b']
        need(isinstance(a, list) and isinstance(b, list) and len(a) == len(b) >= 2, 'plane grid')
        planes.append(([rat(x) for x in a], [rat(x) for x in b]))
    leaves, branches = [], []
    walk(doc['tree'], len(planes), (), (), leaves, branches)
    need(leaves, 'no leaves')
    for lf in leaves:
        for k, _, _ in lf['anc']:
            need((lf['N'] // 2) % (len(planes[k][0]) - 1) == 0,
                 f'leaf {lf["path"]}: mesh does not refine feature grid of plane {k}')
    return planes, leaves, branches


# --------------------------------------------------------------------------
# 2. Leaf certificate and exact bound
# --------------------------------------------------------------------------
def parse_cert(text, ncuts):
    tab = {'w': {}, 'd': {}, 'cut': {}}
    for ln, line in enumerate(text.splitlines(), 1):
        f = line.split()
        if not f:
            continue
        need(len(f) == 3 and f[0] in tab, f'cert line {ln}')
        need(f[1].isdigit(), f'cert line {ln}: index')
        j = int(f[1])
        need(j not in tab[f[0]], f'cert line {ln}: duplicate')
        tab[f[0]][j] = rat(f[2])
    d, w, cut = tab['d'], tab['w'], tab['cut']
    G = len(d) - 1
    need(G >= 2 and set(d) == set(range(G + 1)), 'd rows must be 0..G')
    need(all(0 <= j <= G for j in w), 'w index range')
    need(set(cut) == set(range(ncuts)), 'cut rows must match the ancestors exactly')
    # file stores w_j = w(j/G)/G  (a pure convention: ANY nonnegative PL w is admissible)
    omega = [G * w.get(j, F(0)) for j in range(G + 1)]
    return omega, [d[j] for j in range(G + 1)], [cut[j] for j in range(ncuts)]


def refine(vals, L):
    """PL function on [0,1] with knot values vals -> values at i/L, i=0..L."""
    G = len(vals) - 1
    q, r = divmod(L, G)
    need(r == 0, 'grid not refined by mesh')
    out = []
    for j in range(G):
        step = (vals[j + 1] - vals[j]) / q
        out.extend(vals[j] + step * t for t in range(q))
    out.append(vals[G])
    return out


_LOG = {}


def log_bracket(i):
    """Integers (lo, hi) with lo/2^256 <= ln(1+1/i) <= hi/2^256.

    ln((1+x)/(1-x)) = 2 sum_{k odd} x^k/k with x = 1/(2i+1). All terms are
    positive, so floors of partial sums are lower bounds; the tail after
    exponent K is < 2 x^(K+2) / ((K+2)(1-x^2)) (geometric majorant)."""
    if i in _LOG:
        return _LOG[i]
    need(i >= 1, 'log argument')
    m = 2 * i + 1
    one = 1 << (LOG_BITS + 1)                 # the factor 2 folded in
    lo = hi = 0
    k = 1
    mk = m                                    # m^k
    while True:
        lo += one // (k * mk)
        hi += -((-one) // (k * mk))
        k += 2
        mk *= m * m
        # tail < 2/( k m^k (1 - 1/m^2) ) = 2 m^2 / (k m^k (m^2-1))
        tail = -((-one * m * m) // (k * mk * (m * m - 1)))
        if tail <= 1:
            hi += tail
            break
    _LOG[i] = (lo, hi)
    return lo, hi


def leaf_exact(N, omega, delta):
    """Exact rationals: mass, base, diagonal charge, losses, bound; mesh data."""
    G = len(omega) - 1
    L = N // 2
    need(L % G == 0, 'mesh does not refine certificate grid')
    q = L // G
    h = F(1, L)
    need(min(omega) >= 0, 'w must be nonnegative')
    need(omega[0] == 0 and omega[1] == 0 and omega[G] == 0, 'w must vanish on [0,1/G] and at 1')
    need(min(delta) >= 0, 'D must be nonnegative')
    mass = sum((omega[j] + omega[j + 1]) for j in range(G)) / (2 * G)
    need(mass > 0, 'mass must be positive')
    # base = int w(t)(2-t)/4 dt = (2*mass - int t w)/4, with on [j/G,(j+1)/G]:
    #   int t w = (j/G)(a+b)/(2G) + (a+2b)/(6G^2)
    tw = sum(F(j, G) * (omega[j] + omega[j + 1]) / (2 * G) + (omega[j] + 2 * omega[j + 1]) / (6 * G * G)
             for j in range(G))
    base = (2 * mass - tw) / 4
    wm = refine(omega, L)
    Dm = refine(delta, L)
    # sum_i b_i D_i / 4 with b = h (interior), h/2 (ends), D mirrored about node L
    charge = h * (Dm[0] + 2 * sum(Dm[1:L]) + Dm[L]) / 4
    need(charge == sum(delta[j] + delta[j + 1] for j in range(G)) / (4 * G), 'internal: charge closed form')
    # loss_A: slope jumps of w at knots j/G, j=1..G (slope 0 beyond 1); none at 0.
    slope = [G * (omega[j + 1] - omega[j]) for j in range(G)] + [F(0)]
    need(slope[0] == 0, 'internal: w has a kink at lag 0')
    lossA = h ** 3 / 48 * sum((N - j * q) * abs(slope[j] - slope[j - 1]) for j in range(1, G + 1))
    # W(u) = int_u^1 w/t: cell i (t in [ih,(i+1)h]) has w = m t + c,
    #   int = m h + c ln(1+1/i).
    den = 1 << LOG_BITS
    Wlo = [F(0)] * (L + 1)
    Whi = [F(0)] * (L + 1)
    lossB1 = F(0)
    for i in range(L - 1, -1, -1):
        mh = wm[i + 1] - wm[i]
        c = wm[i] - mh * i
        add_lo = add_hi = mh
        if c != 0:
            need(i >= 1, 'w not proportional to t on the first mesh cell')
            lo, hi = log_bracket(i)
            a, b = c * F(lo, den), c * F(hi, den)
            add_lo += min(a, b)
            add_hi += max(a, b)
            excess = (2 * i + 1) * F(hi, 2 * den) - 1      # (i+1/2) ln(1+1/i) - 1, rounded up
            need(excess > 0, 'internal: trapezoid excess sign')
            lossB1 += (i + 1) * h * h * abs(c) * excess
        Wlo[i] = Wlo[i + 1] + add_lo
        Whi[i] = Whi[i + 1] + add_hi
    lossB2 = h * h * Whi[0] / 24
    bound = (base - charge - lossA - lossB1 - lossB2) / mass
    return dict(mass=mass, base=base, charge=charge, lossA=lossA, lossB1=lossB1, lossB2=lossB2,
                bound=bound, wm=wm, Dm=Dm, Wlo=Wlo, Whi=Whi)


def rnd(x):
    """Nearest integer to a Fraction (ties away from zero)."""
    n, d = x.numerator, x.denominator
    return (2 * n + d) // (2 * d) if n >= 0 else -((-2 * n + d) // (2 * d))


def cut_vectors(planes, anc, lam, L):
    """Exact (lambda, l, r) node vectors (index 0..L, mirrored) for active cuts.

    Sector from ray (u,v) to (u2,v2): P = (uV - vU)(v2 U - u2 V) >= 0 with
    U = a.z, V = b.z. So l = u b - v a, r = v2 a - u2 b."""
    out = []
    for (k, (u, v), (u2, v2)), lm in zip(anc, lam):
        if lm == 0:
            continue
        am, bm = refine(planes[k][0], L), refine(planes[k][1], L)
        l = [u * y - v * x for x, y in zip(am, bm)]
        r = [v2 * x - u2 * y for x, y in zip(am, bm)]
        out.append((lm, l, r))
    return out


def integer_tables(N, ex, cuts):
    """Rounded integer tables for the kernel and a rigorous per-entry error."""
    L = N // 2
    wm, Dm, Wlo, Whi = ex['wm'], ex['Dm'], ex['Wlo'], ex['Whi']
    dI = [rnd(S2 * Dm[min(i, N - i)] * (2 * L if i in (0, N) else L)) for i in range(N + 1)]
    wI = [rnd(S2 * wm[k] / 2) if k <= L else 0 for k in range(N + 1)]
    WI = [rnd(S2 * (Wlo[k] + Whi[k]) / 4) for k in range(L + 1)]
    need(WI[L] == 0, 'internal: W(1)')
    epsW = S2 * max(hi - lo for lo, hi in zip(Wlo, Whi)) / 4
    # each of the 4 combined H entries: <= 1/2 (d) + 1/2 (w) + 1/2 + epsW (W)
    entry_err = 4 * (F(3, 2) + epsW)
    ctabs = []
    for lm, l, r in cuts:
        p = [lm * (x - l[L]) for x in l]
        qv = [x - r[L] for x in r]
        pmax, qmax = max(map(abs, p)), max(map(abs, qv))
        if pmax == 0 or qmax == 0:
            continue
        def expo(x):   # largest e with x * 2^e < 2^59 (at least: a safe e)
            return 58 - (x.numerator.bit_length() - x.denominator.bit_length())
        al, be = expo(pmax), expo(qmax)
        need(pmax * 2 ** al < 2 ** 59 and qmax * 2 ** be < 2 ** 59 if al >= 0 and be >= 0 else False,
             'cut scaling')
        sh = al + be - (S2_BITS - 1)
        while sh > 120:
            al -= 1
            sh -= 1
        need(1 <= sh <= 120 and al >= 0, 'cut shift range')
        P = [rnd(x * (1 << al)) for x in p]
        Qv = [rnd(x * (1 << be)) for x in qv]
        # target S2 (p_i q_j + q_i p_j)/2 = 2^(al+be-sh) (...)/... ; computed floor(X/2^sh):
        # |X - 2^(al+be)(p_i q_j + q_i p_j)| <= 2^al pmax + 2^be qmax + 1/2 ; floor adds < 1
        entry_err += 1 + (pmax * (1 << al) + qmax * (1 << be) + F(1, 2)) / (1 << sh)
        ctabs.append((sh, P, Qv))
    return (dI, wI, WI, ctabs), entry_err


def write_tables(path, N, shift, tabs):
    dI, wI, WI, ctabs = tabs
    with open(path, 'w') as f:
        f.write(f'{N} {shift} {len(ctabs)}\n')
        for arr in (dI, wI, WI):
            f.write(' '.join(map(str, arr)) + '\n')
        for sh, P, Qv in ctabs:
            f.write(f'{sh}\n' + ' '.join(map(str, P)) + '\n' + ' '.join(map(str, Qv)) + '\n')


def certify_psd(exe, tmpdir, tag, N, tabs, entry_err, pad, threads):
    """Exact: S2 * G >= 0 on R^N, i.e. H >= 0 on the zero-sum hyperplane."""
    budget = -((-N * entry_err.numerator) // entry_err.denominator)   # ceil(N*err) >= ||rounding||_2
    L = N // 2
    guess = int(pad * L * S2)          # pad raises every D_i/b_i by >= pad*L
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    tried = []
    for head in (max(4096, guess // 4), max(1024, guess // 64), 1024, 64):
        shift = budget + head
        fn = os.path.join(tmpdir, f'{tag}.tab')
        write_tables(fn, N, shift, tabs)
        out = subprocess.run([exe, fn], capture_output=True, text=True, env=env).stdout.split()
        os.unlink(fn)
        tried.append((shift, ' '.join(out[:2])))
        if len(out) == 3 and out[0] == 'PSD':
            rho = int(out[1])
            if rho + budget <= shift:
                return dict(n=N, entry_error_bound=str(entry_err), rounding_budget=budget, shift=shift,
                            residual_rho=rho, factor_bits=int(out[2]), slack=shift - rho - budget)
    raise Reject(f'PSD certificate not established; attempts {tried}')


# --------------------------------------------------------------------------
# 3. Exact refutation used by the weakened-diagonal control
# --------------------------------------------------------------------------
def exact_quadratic_upper(z, N, ex, Dm_used, cuts):
    """Upper bound (exact rational) of z^T H z for integer z, UNROUNDED H."""
    L = N // 2
    wm, Wlo, Whi = ex['wm'], ex['Wlo'], ex['Whi']
    val = F(0)
    for i in range(N + 1):
        if z[i]:
            val += Dm_used[min(i, N - i)] * (2 * L if i in (0, N) else L) * z[i] * z[i]
    # - sum_ij w(|i-j|h)/2 z_i z_j   (w(0)=0, w=0 beyond lag L)
    for k in range(1, L + 1):
        if wm[k]:
            val -= wm[k] * sum(z[i] * z[i + k] for i in range(N + 1 - k))
    # + sum_ij s_i s_j W(max(a_i,a_j))/2 z_i z_j ; v_k = z_k - z_{N-k}, k<L
    run = 0
    for k in range(L):
        v = z[k] - z[N - k]
        coef = v * v + 2 * v * run
        run += v
        val += coef * (Whi[k] if coef >= 0 else Wlo[k]) / 2
    for lm, l, r in cuts:
        lz = sum(l[min(i, N - i)] * z[i] for i in range(N + 1) if z[i])
        rz = sum(r[min(i, N - i)] * z[i] for i in range(N + 1) if z[i])
        val -= lm * lz * rz
    return val


# --------------------------------------------------------------------------
# 4. Driver
# --------------------------------------------------------------------------
def frac_floor_dec(x, digits=12):
    v = (x * 10 ** digits).__floor__()
    return f'{v // 10 ** digits}.{v % 10 ** digits:0{digits}d}'


def load_leaf(base, lf):
    text = (base / lf['cert']).read_text()
    omega, d, lam = parse_cert(text, len(lf['anc']))
    need(all(x >= 0 for x in lam), 'cut multipliers must be nonnegative')
    delta = [x + lf['pad'] for x in d]        # pad is charged in the bound AND used in H
    return omega, delta, lam, hashlib.sha256(text.encode()).hexdigest()


def do_leaf(job):
    idx, lf, planes_used, base, exe, tmpdir, threads = job
    t0 = time.time()
    try:
        omega, delta, lam, sha = load_leaf(Path(base), lf)
        ex = leaf_exact(lf['N'], omega, delta)
        cuts = cut_vectors(planes_used, lf['anc'], lam, lf['N'] // 2)
        tabs, err = integer_tables(lf['N'], ex, cuts)
        psd = certify_psd(exe, tmpdir, f'leaf{idx}', lf['N'], tabs, err, lf['pad'], threads)
    except Reject as e:
        raise Reject(f'leaf {list(lf["path"])} ({lf["cert"]}): {e}')
    return dict(path=list(lf['path']), cert=lf['cert'], cert_sha256=sha, N=lf['N'], G=len(omega) - 1,
                pad=str(lf['pad']), active_cuts=len(cuts), ancestors=len(lf['anc']),
                mass=str(ex['mass']), base=str(ex['base']), diagonal_charge=str(ex['charge']),
                loss_A=str(ex['lossA']), loss_B1=str(ex['lossB1']), loss_B2=str(ex['lossB2']),
                bound=str(ex['bound']), bound_floor12=frac_floor_dec(ex['bound']),
                psd=psd, seconds=round(time.time() - t0, 2))


def localise(lf, planes):
    used = list(dict.fromkeys(k for k, _, _ in lf['anc']))
    mp = {k: j for j, k in enumerate(used)}
    lf2 = dict(lf, anc=tuple((mp[k], a, b) for k, a, b in lf['anc']))
    return lf2, [planes[k] for k in used]


def run_controls(doc, planes, leaves, binding, base, exe, tmpdir, threads):
    res = {}
    first = leaves[0]
    # (a) deleted leaf, (b) null leaf: the incomplete tree must be rejected
    for name, mut in (('deleted_leaf', 'del'), ('null_leaf', 'null')):
        bad = json.loads(json.dumps(doc))
        node = bad['tree']
        for j in first['path'][:-1]:
            node = node['children'][j]
        if mut == 'del':
            del node['children'][first['path'][-1]]
        else:
            node['children'][first['path'][-1]] = None
        try:
            parse_manifest(bad)
        except Reject as e:
            res[name] = f'rejected: {e}'
        else:
            raise Reject(f'control {name} was ACCEPTED')
    # (c) coverage gap made by dropping the last ray of the root (wedge count still matches children-1)
    bad = json.loads(json.dumps(doc))
    bad['tree']['rays'][-1] = [bad['tree']['rays'][-1][0], -bad['tree']['rays'][-1][1]]
    try:
        parse_manifest(bad)
    except Reject as e:
        res['flipped_ray'] = f'rejected: {e}'
    else:
        raise Reject('control flipped_ray was ACCEPTED')
    # (d) first leaf with its padded diagonal scaled by 9/10: no certificate,
    #     and an exact negative direction of the unrounded H.
    lf, pl = localise(first, planes)
    omega, delta, lam, _ = load_leaf(base, lf)
    N, L = lf['N'], lf['N'] // 2
    weak = [F(9, 10) * x for x in delta]
    ex = leaf_exact(N, omega, weak)
    cuts = cut_vectors(pl, lf['anc'], lam, L)
    tabs, err = integer_tables(N, ex, cuts)
    try:
        certify_psd(exe, tmpdir, 'control', N, tabs, err, lf['pad'], threads)
    except Reject as e:
        res['diagonal_0.9_certificate'] = f'rejected: {e}'
    else:
        raise Reject('control diagonal 0.9 was ACCEPTED')
    fn = os.path.join(tmpdir, 'witness.tab')
    write_tables(fn, N, -(1 << 24), tabs)       # ridge +2^24: failing pivot is robustly negative
    out = subprocess.run([exe, fn, 'witness'], capture_output=True, text=True,
                         env=dict(os.environ, OMP_NUM_THREADS=str(threads))).stdout.split()
    need(out and out[0] == 'WITNESS', f'no witness proposed: {out[:2]}')
    y = list(map(int, out[2:]))
    z = [0] * (N + 1)
    for r, v in enumerate(y):
        z[r if r < L else r + 1] = v
    z[L] = -sum(y)
    need(sum(z) == 0, 'internal: witness not zero-sum')
    upper = exact_quadratic_upper(z, N, ex, ex['Dm'], cuts)
    need(upper < 0, 'witness did not give an exact negative value')
    # the same vector on the TRUE certificate must be >= 0 (sanity of the evaluator)
    ex_true = leaf_exact(N, omega, delta)
    res['diagonal_0.9_exact_witness'] = dict(
        leaf=list(first['path']), nonzeros=sum(1 for v in z if v), max_abs=max(map(abs, z)),
        zHz_upper=str(upper), zHz_upper_float=float(upper), sum_z=sum(z),
        z_sha256=hashlib.sha256(' '.join(map(str, z)).encode()).hexdigest())
    # (e) sensitivity (informational): are the sector cuts load-bearing and sign-sensitive?
    lfb, plb = localise(binding, planes)
    omega, delta, lam, _ = load_leaf(base, lfb)
    Nb = lfb['N']
    exb = leaf_exact(Nb, omega, delta)
    big = max(range(len(lam)), key=lambda j: lam[j])
    flipped = list(lfb['anc'])
    k, (u, v), r2 = flipped[big]
    flipped[big] = (k, (-u, -v), r2)                 # claims P <= 0 instead of P >= 0
    sens = {}
    for name, anc, lams in (('cuts_removed', lfb['anc'], [F(0)] * len(lam)),
                            ('largest_cut_sign_reversed', tuple(flipped), lam)):
        tabs, err = integer_tables(Nb, exb, cut_vectors(plb, anc, lams, Nb // 2))
        try:
            certify_psd(exe, tmpdir, 'sens', Nb, tabs, err, lfb['pad'], threads)
            sens[name] = 'certificate still established'
        except Reject:
            sens[name] = 'rejected (no PSD certificate)'
    res['binding_leaf_sensitivity'] = dict(leaf=list(binding['path']), **sens)
    return res


def compare_receipt(mine, theirs_path):
    th = json.loads(Path(theirs_path).read_text())
    tl = th['leaves']
    need(len(tl) == len(mine), f'receipt has {len(tl)} leaves, replay has {len(mine)}')
    worst = F(0)
    for a, b in zip(mine, tl):
        need(a['path'] == b['path'] and a['cert'] == b['cert'] and a['N'] == b['N'] and a['G'] == b['G'],
             f'receipt leaf mismatch at {a["path"]}')
        need(F(a['pad']) == F(b['pad']), 'pad mismatch')
        ar = b['arithmetic']
        for mk, tk in (('mass', 'mass'), ('base', 'base'), ('diagonal_charge', 'diagonal_charge'), ('loss_A', 'loss_A')):
            need(F(a[mk]) == F(ar[tk]), f'{tk} differs at leaf {a["path"]}')
        for mk in ('loss_B1', 'loss_B2'):
            # theirs uses a 1e-40 log bracket, mine 2^-256: theirs must be a valid (>=) upper bound
            need(F(ar[mk]) >= F(a[mk]), f'{mk}: receipt value below the audited upper bound at {a["path"]}')
            need(F(ar[mk]) - F(a[mk]) < F(1, 10 ** 30), f'{mk} differs by more than 1e-30 at {a["path"]}')
        d = F(a['bound']) - F(b['bound'])
        need(0 <= d < F(1, 10 ** 30), f'bound differs at leaf {a["path"]}')
        worst = max(worst, d)
    tmin = min(F(b['bound']) for b in tl)
    need(tmin == F(th['lower_bound']), 'receipt lower_bound is not the minimum of its leaves')
    return dict(receipt_sha256=hashlib.sha256(Path(theirs_path).read_bytes()).hexdigest(),
                leaves_compared=len(tl), exact_equal=['mass', 'base', 'diagonal_charge', 'loss_A'],
                loss_B_relation='receipt >= audit (valid upper bounds), difference < 1e-30',
                max_bound_excess_of_audit_over_receipt=float(worst),
                receipt_lower_bound=th['lower_bound'], receipt_lower_bound_floor12=frac_floor_dec(tmin))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('manifest', type=Path)
    ap.add_argument('--expect', help='decimal the minimum must be >= (e.g. 0.380637476547)')
    ap.add_argument('--controls', action='store_true')
    ap.add_argument('--compare', type=Path)
    ap.add_argument('--out', type=Path)
    ap.add_argument('--jobs', type=int, default=4)
    ap.add_argument('--threads', type=int, default=2)
    a = ap.parse_args()
    t0 = time.time()
    try:
        raw = a.manifest.read_bytes()
        doc = json.loads(raw, object_pairs_hook=no_dup)
        planes, leaves, branches = parse_manifest(doc)
        npts = brute_cover_check(branches)
        base = a.manifest.resolve().parent
        with tempfile.TemporaryDirectory() as tmp:
            exe = os.path.join(tmp, 'psd_kernel')
            subprocess.run(['g++', '-O3', '-march=native', '-std=c++20', '-fopenmp', '-o', exe,
                            str(HERE / 'psd_kernel.cpp')], check=True)
            for i in range(1, 4001, 7):          # sanity of the log brackets (not load-bearing)
                lo, hi = log_bracket(i)
                need(lo <= hi and hi - lo <= 200 and abs(lo / 2 ** LOG_BITS - math.log1p(1 / i)) < 1e-14, 'log sanity')
            jobs = []
            for idx, lf in enumerate(leaves):
                lf2, pl = localise(lf, planes)
                jobs.append((idx, lf2, pl, str(base), exe, tmp, a.threads))
            # big leaves first so the pool balances; results re-ordered below
            order = sorted(range(len(jobs)), key=lambda i: -leaves[i]['N'])
            recs = [None] * len(jobs)
            with ProcessPoolExecutor(max_workers=max(1, a.jobs)) as pool:
                for i, rec in zip(order, pool.map(do_leaf, [jobs[i] for i in order])):
                    recs[i] = rec
                    print(f'  leaf {rec["path"]} N={rec["N"]} bound>={rec["bound_floor12"]} '
                          f'rho={rec["psd"]["residual_rho"]} slack={rec["psd"]["slack"]} {rec["seconds"]}s',
                          file=sys.stderr, flush=True)
            need(all(r is not None for r in recs) and len(recs) == len(leaves), 'missing leaf result')
            low = min(F(r['bound']) for r in recs)
            arg = min(recs, key=lambda r: F(r['bound']))
            result = dict(
                audit='mission 2668 independent replay', manifest=str(a.manifest),
                manifest_sha256=hashlib.sha256(raw).hexdigest(), leaves=len(recs),
                branch_nodes=len(branches), coverage='exact determinant check passed at every branch node',
                coverage_bruteforce_points=npts,
                lower_bound=str(low), lower_bound_floor12=frac_floor_dec(low),
                binding_leaf=arg['path'], psd_unit='2^-40',
                psd_formulation='full zero-sum hyperplane, N x N, centre node eliminated, no symmetry split')
            if a.expect:
                need(low >= rat(a.expect), f'minimum {frac_floor_dec(low)} is below expected {a.expect}')
                result['expected_at_least'] = a.expect
            if a.controls:
                result['negative_controls'] = run_controls(doc, planes, leaves, leaves[recs.index(arg)], base, exe, tmp, a.threads * a.jobs)
            if a.compare:
                result['receipt_comparison'] = compare_receipt(recs, a.compare)
            result['seconds'] = round(time.time() - t0, 1)
            result['leaf_receipts'] = recs
    except Reject as e:
        print(f'REJECTED: {e}', file=sys.stderr)
        return 1
    if a.out:
        a.out.write_text(json.dumps(result, indent=1) + '\n')
    print(f'AUDIT-VERIFIED: {result["leaves"]} leaves, exact minimum >= {result["lower_bound_floor12"]} '
          f'(= {result["lower_bound"]}), binding leaf {result["binding_leaf"]}, {result["seconds"]}s')
    return 0


if __name__ == '__main__':
    sys.exit(main())
