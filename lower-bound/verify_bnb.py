#!/usr/bin/env python3
"""Verify a continuum lower bound from a complete certificate tree.

Usage: python3 verify_bnb.py [proof.json] [--target RATIONAL] [--controls]
Requires g++ with OpenMP. The floating-point Cholesky only proposes a factor;
acceptance uses exact arithmetic. See ../wave5-lower/PROOF.md §§1–4 for the
unbranched reduction and interpolation losses inherited by every leaf.

Planes are piecewise linear on [0,1], reflected about x=1 onto [0,2] (so
node 0 is an endpoint and the last node is the centre). Their moments are
against f=h-1/2. Leaf meshes must refine the certificate and all ancestor
plane grids. Certificate paths are relative to the manifest's directory.
The d indices must be exactly 0..G; missing w entries are zero. Each cut
line names one ancestor (root first), or one pair of oriented forms (see
ORIENTED_SLABS.md), including zero multipliers; lambda multiplies
(l r^T + r l^T)/2 in the full nodal matrix. The pad is added to
D at every knot and charged in the bound, not just in the PSD check. The
proof's bound is the minimum of the exact bounds of all leaves.
"""

import argparse
import hashlib
import os
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction as Fr
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import sys
import tempfile

S = 10**12
SQRT_S = 10**6
MAX_N = 8192
MAX_CUTS = 4096
HEADROOM = 1024  # integer block units for the exact factor residual
# Each rounded H entry is within 1.5+1e-6 scaled units. Odd combines 2
# entries; even combines 5 entries with absolute coefficient sum 8.
ODD_ERROR, EVEN_ERROR = 4, 13
TARGET = Fr('0.3806615')


class InvalidProof(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise InvalidProof(message)


def rat(s):
    require(isinstance(s, str), 'expected a rational string')
    try:
        return Fr(s)
    except (ValueError, ZeroDivisionError) as err:
        raise InvalidProof(f'invalid rational: {s!r}') from err


def unique_object(pairs):
    obj = {}
    for k, v in pairs:
        require(k not in obj, f'duplicate JSON key: {k!r}')
        obj[k] = v
    return obj


def has_keys(obj, *keys):
    return isinstance(obj, dict) and obj.keys() == set(keys)


@dataclass(frozen=True)
class Leaf:
    address: tuple
    cuts: tuple
    cert: str
    N: int
    pad: Fr


def parse_tree(doc):
    """Return planes and all leaves. No incomplete tree passes."""
    oriented = has_keys(doc, 'anchor', 'tree')
    planes = []
    if oriented:
        row = doc['anchor']
        require(isinstance(row, list) and len(row) >= 2, 'invalid anchor grid')
        anchor = tuple(map(rat, row))
    else:
        require(has_keys(doc, 'planes', 'tree'), 'expected tree with either planes or anchor')
        require(isinstance(doc['planes'], list), 'planes must be an array')
        anchor = None
        for plane in doc['planes']:
            require(has_keys(plane, 'a', 'b'), 'plane must contain a and b')
            a, b = plane['a'], plane['b']
            require(isinstance(a, list) and isinstance(b, list) and len(a) == len(b) >= 2,
                    'plane features must use the same grid including both endpoints')
            planes.append((tuple(map(rat, a)), tuple(map(rat, b))))
    leaves = []
    todo = [(doc['tree'], (), (), (anchor,) if oriented else ())]
    while todo:
        obj, address, cuts, pos = todo.pop()
        location = 'tree' + ''.join(f'/{j}' for j in address)
        if has_keys(obj, 'cert', 'N', 'pad'):
            N, cert, pad = obj['N'], obj['cert'], rat(obj['pad'])
            require(isinstance(cert, str) and cert and not Path(cert).is_absolute(),
                    f'{location}: expected a relative certificate filename')
            require(type(N) is int and 4 <= N <= MAX_N and N % 2 == 0,
                    f'{location}: N must be even and in [4,{MAX_N}]')
            require(pad >= 0, f'{location}: padding must be nonnegative')
            if oriented:
                require((N // 2) % (len(anchor) - 1) == 0,
                        f'{location}: mesh does not refine the common form grid')
            else:
                for k, _, _ in cuts:
                    require((N // 2) % (len(planes[k][0]) - 1) == 0,
                            f'{location}: mesh does not refine ancestor plane {k}')
            leaves.append(Leaf(address, cuts, cert, N, pad))
            continue
        if oriented:
            require(has_keys(obj, 'form', 'slopes', 'children'), f'{location}: invalid slab branch')
            form, slopes, children = obj['form'], obj['slopes'], obj['children']
            require(isinstance(form, list) and len(form) == len(anchor),
                    f'{location}: form must use the anchor grid')
            form = tuple(map(rat, form))
            require(isinstance(slopes, list) and slopes, f'{location}: need at least one slope')
            slopes = tuple(map(rat, slopes))
            require(all(s < t for s, t in zip(slopes, slopes[1:])),
                    f'{location}: slopes must be strictly ascending')
            require(isinstance(children, list) and len(children) == len(slopes) + 1,
                    f'{location}: need one child per slab')
            diffs = [tuple(b - s*a for a, b in zip(anchor, form)) for s in slopes]
            for j in reversed(range(len(children))):
                # With A >= 0, thresholds s*A are ordered even if A = 0.
                # A single global sign suffices throughout the tree.
                child_pos = pos
                if j > 0:
                    child_pos += (diffs[j-1],)
                if j < len(slopes):
                    child_pos += (tuple(-x for x in diffs[j]),)
                n = len(child_pos)
                require(n*(n-1)//2 <= MAX_CUTS, f'{location}: too many pair products')
                child_cuts = list(cuts)
                for r in range(len(pos), n):
                    for i in range(r):
                        k = len(planes)
                        planes.append((child_pos[r], child_pos[i]))
                        child_cuts.append((k, (1, 0), (0, 1)))
                todo.append((children[j], address+(j,), tuple(child_cuts), child_pos))
            continue
        if has_keys(obj, 'moments', 'children'):
            # More generally the sequence of moment functionals may leave
            # one 2D plane. If m_last=-m_first, at least one adjacent pair
            # has product <=0 (including when some moment is zero).
            ms, children = obj['moments'], obj['children']
            require(isinstance(ms, list) and len(ms) >= 3 and isinstance(children, list)
                    and len(children)+1 == len(ms), f'{location}: incomplete antipodal path')
            require(isinstance(ms[0], list) and len(ms[0]) >= 2, f'{location}: invalid moment grid')
            require(all(isinstance(row,list) and len(row)==len(ms[0]) for row in ms),
                    f'{location}: path needs one common grid')
            ms = [tuple(map(rat,row)) for row in ms]
            require(all(x == -y for x,y in zip(ms[0], ms[-1])), f'{location}: endpoints not antipodal')
            require(len(cuts) < MAX_CUTS, f'{location}: too many ancestors')
            for j in reversed(range(len(children))):
                k = len(planes)
                planes.append((tuple(-y for y in ms[j+1]), ms[j]))
                todo.append((children[j], address+(j,), cuts+((k,(1,0),(0,1)),), pos))
            continue
        require(has_keys(obj, 'plane', 'rays', 'children'), f'{location}: missing or invalid leaf/branch')
        k, rays, children = obj['plane'], obj['rays'], obj['children']
        require(type(k) is int and 0 <= k < len(doc['planes']), f'{location}: invalid plane index')
        require(isinstance(rays, list) and len(rays) >= 2, f'{location}: need at least two rays')
        require(isinstance(children, list) and len(children) == len(rays),
                f'{location}: need one child per wedge (including the last wedge)')
        require(len(cuts) < MAX_CUTS, f'{location}: too many ancestors')
        for j, r in enumerate(rays):
            require(isinstance(r, list) and len(r) == 2 and all(type(x) is int for x in r),
                    f'{location}: rays must be integer pairs')
            require(r == [1, 0] if j == 0 else r[1] > 0,
                    f'{location}: rays must start at [1,0] and then lie in the open upper half-plane')
        endpoints = [tuple(r) for r in rays] + [(-1, 0)]
        # Exact determinants: within this half-plane, positive means strictly
        # advancing by < pi. Shared endpoints and the two antipodal horizontal
        # endpoints cover every projective direction once up to shared edges.
        # At (A,B)=0 all cuts hold; otherwise orient (A,B) into the half-plane
        # and take the wedge containing it. Both cross-products are then >=0;
        # reversing (A,B) preserves their product, including on the rays.
        for j in reversed(range(len(rays))):
            left, right = endpoints[j:j+2]
            require(left[0]*right[1] - left[1]*right[0] > 0,
                    f'{location}: wedge {j} is not strictly ascending with width < pi')
            todo.append((children[j], address + (j,), cuts + ((k, left, right),), pos))
    require(leaves, 'proof has no leaves')
    return planes, leaves


def missing_leaf_controls(doc, first):
    for replace in (False, True):
        broken = deepcopy(doc)
        if first.address:
            node = broken['tree']
            for j in first.address[:-1]:
                node = node['children'][j]
            j = first.address[-1]
            if replace:
                node['children'][j] = None
            else:
                del node['children'][j]
        else:
            broken['tree'] = None
        try:
            parse_tree(broken)
        except InvalidProof:
            continue
        raise InvalidProof('missing-leaf negative control was accepted')


def parse_cert(text, leaf):
    tables = {t: {} for t in ('w', 'd', 'cut')}
    for n, line in enumerate(text.splitlines(), 1):
        fields = line.split()
        if not fields:
            continue
        require(len(fields) == 3 and fields[0] in tables, f'line {n}: expected w, d, or cut row')
        tag, j, value = fields
        j = int(j)
        require(j >= 0 and j not in tables[tag], f'line {n}: invalid or duplicate {tag} index')
        tables[tag][j] = rat(value)
    w, d, lam = (tables[t] for t in ('w', 'd', 'cut'))
    G = len(d) - 1
    require(G >= 3 and d.keys() == set(range(G + 1)), 'd must contain every knot 0..G, G >= 3')
    require((leaf.N // 2) % G == 0, 'mesh does not refine the certificate grid')
    require(all(j <= G for j in w), 'w index out of range')
    require(lam.keys() == set(range(len(leaf.cuts))),
            'need exactly the cut multipliers prescribed by the leaf path')
    omega = [G * w.get(j, Fr(0)) for j in range(G+1)]
    delta = [d[j] + leaf.pad for j in range(G+1)]
    multipliers = [lam[j] for j in range(len(leaf.cuts))]
    require(not (omega[0] or omega[1] or omega[-1]), 'w must vanish on [0,1/G] and at 1')
    require(min(omega) >= 0 and min(delta) >= 0 and all(x >= 0 for x in multipliers),
            'w, padded D, and all cut multipliers must be nonnegative')
    return omega, delta, multipliers


def interpolate(values, L):
    G = len(values) - 1
    q = L // G  # all grids are prevalidated
    return [((q-r)*values[j] + r*values[j+1])/q
            for j in range(G) for r in range(q)] + [values[-1]]


def nearest(x):
    n, d = x.numerator, x.denominator
    return (1 if n >= 0 else -1) * ((2*abs(n) + d)//(2*d))


def ceil(x):
    return -(-x.numerator // x.denominator)


@lru_cache(maxsize=MAX_N//2)
def log_bracket(i):
    # log(1 + 1/i) = 2 sum_{k odd} x^k/k, x=1/(2i+1).
    # After a partial sum the rest is bounded by its first term / (1-x*x).
    x = Fr(1, 2*i+1)
    square = x*x
    p, k, s = 2*x, 1, Fr(0)
    while True:
        s += p/k
        p, k = p*square, k+2
        remainder = p/k/(1-square)
        if remainder < Fr(1, 10**45):
            break
    scale = 10**40
    t = s*scale
    return Fr(t.numerator//t.denominator, scale), Fr(ceil((s+remainder)*scale), scale)


def diagonal_table(Dh):
    L = len(Dh)-1
    half = [nearest(S*L*2*Dh[0])] + [nearest(S*L*D) for D in Dh[1:]]
    return half + half[-2::-1]


def continuum(N, omega, delta, details=None):
    """Wave5 kernel, exact arithmetic bound and its rounded matrix tables."""
    G, L = len(omega)-1, N//2
    h, q = Fr(1, L), L//G
    mass = sum((omega[j]+omega[j+1])/(2*G) for j in range(G))
    require(mass > 0, 'zero shift mass')
    # Exact integral of linear w times linear (2-t)/4.
    base = Fr(0)
    for j in range(G):
        t0, t1 = Fr(j, G), Fr(j+1, G)
        a, b = omega[j], omega[j+1]
        base += (a*(2-t0) + (a+b)*(4-t0-t1) + b*(2-t1))/(24*G)
    wf = interpolate(omega, L)
    Dh = interpolate(delta, L)
    Dn = Dh + Dh[-2::-1]
    hats = [h/2] + [h]*(N-1) + [h/2]
    diagterm = sum(b*D for b, D in zip(hats, Dn))/4

    Wlo, Whi = [Fr(0)]*(L+1), [Fr(0)]*(L+1)
    lossB1 = Fr(0)
    for i in range(L-1, -1, -1):
        dhm = wf[i+1] - wf[i]  # m*h for w(t)=m*t+c on this cell
        c = wf[i] - dhm*i
        alo = ahi = dhm
        if c:
            require(i > 0, 'nonzero w on first mesh cell')
            lo, hi = log_bracket(i)
            alo += min(c*lo, c*hi)
            ahi += max(c*lo, c*hi)
            lossB1 += (i+1) * h*h * abs(c) * ((i+Fr(1,2))*hi - 1)
        Wlo[i] = Wlo[i+1] + alo
        Whi[i] = Whi[i+1] + ahi
    require(S*(Whi[0]-Wlo[0]) < Fr(1, 10**6), 'W enclosure too wide')  # widths accumulate monotonically
    sig = [G*(omega[j+1]-omega[j]) for j in range(G)] + [Fr(0)]
    lossA = h**3/48 * sum((N-j*q)*abs(sig[j]-sig[j-1]) for j in range(1,G+1))
    lossB2 = h*h*Whi[0]/24
    loss = lossA + lossB1 + lossB2
    if details is not None:
        details.update({k:str(v) for k,v in [('mass',mass),('base',base),('diagonal_charge',diagterm),
                                            ('loss_A',lossA),('loss_B1',lossB1),('loss_B2',lossB2)]})
    wI = [nearest(S*x/2) for x in wf] + [0]*L
    WI = [nearest(S*(lo+hi)/4) for lo, hi in zip(Wlo,Whi)]
    dI = diagonal_table(Dh)
    return (base-diagterm-loss)/mass, (wI, WI, dI)


def pow2(k):
    return Fr(1 << k) if k >= 0 else Fr(1, 1 << -k)


def quantize_pair(p, q):
    """Encode p_i q_j + q_i p_j with exact dyadic rounding/error bounds."""
    pmax, qmax = max(map(abs, p)), max(map(abs, q))
    if not pmax or not qmax:
        return None, Fr(0)

    def exponent(x):
        # Strict upper bound x < 2**(bitlen(num) - bitlen(den) + 1).
        return 60 - x.numerator.bit_length() + x.denominator.bit_length()

    kp, kq = exponent(pmax), exponent(qmax)
    kp = min(kp, 124-kq)
    bits = kp+kq
    require(bits >= 1, 'cut coefficients exceed the verifier range')
    fp, fq = pow2(kp), pow2(kq)
    P = [nearest(fp*x) for x in p]
    Q = [nearest(fq*x) for x in q]
    ep = max(abs(a/fp-x) for a,x in zip(P,p))
    eq = max(abs(a/fq-x) for a,x in zip(Q,q))
    # For each rank-1 term use |(p+e)(q+d)-p*q| <= |p*d|+|q*e|+|e*d|.
    # Two terms plus nearest-integer rounding of their sum in C++.
    err = 2*(pmax*eq + qmax*ep + ep*eq) + Fr(1,2)
    return (bits, P, Q), err


def rank2_tables(planes, leaf, multipliers):
    L = leaf.N//2
    tables, error = [], Fr(0)
    for (k, (u,v), (un,vn)), lam in zip(leaf.cuts, multipliers):
        if not lam:
            continue
        a,b = (interpolate(f, L) for f in planes[k])
        da = [x-a[-1] for x in a[:-1]]
        db = [x-b[-1] for x in b[:-1]]
        # A=a·z and B=b·z exactly: the mesh resolves the PL features. The
        # path constraint is P=(l·z)(r·z)>=0, l=u*b-v*a, r=vn*a-un*b.
        # H = diag(D/b_i) - K - sum lam*sym(l r^T) >= 0 on zero-sum z
        # implies z^T K z <= sum D*z_i^2/b_i - sum lam*P <= sum D*b_i/4.
        # The even basis sends l·z to 2*sum (l_i-l_c)*y_i; the block
        # convention is z^T H z = 2*y^T E*y. Thus subtract the symmetric
        # pair p_i*q_j+q_i*p_j (already scaled by S) from the even block.
        # Reflection-even l,r vanish on odd vectors: no update there.
        p = [SQRT_S*lam*(u*y-v*x) for x,y in zip(da,db)]
        q = [SQRT_S*(vn*x-un*y) for x,y in zip(da,db)]
        t, e = quantize_pair(p,q)
        if t is not None:
            tables.append(t)
            error += e
    return tables, error


PSD_CPP = r'''
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <omp.h>
using ll = long long;
using I = __int128;
using U = unsigned __int128;
using std::vector;
struct Cut { int bits; vector<ll> p, q; };
static size_t row(int i) { return size_t(i)*(i+1)/2; }
static U mag(I a) { return a < 0 ? U(-a) : U(a); } // callers prove |a| < 2^127
static U rounded_abs(U a, int bits) { return (a+(U(1)<<(bits-1)))>>bits; }

int main(int argc, char **argv) {
    const bool propose = argc == 3 && std::string(argv[2]) == "witness";
    if (argc != 2 && !propose) return 2;
    std::ifstream f(argv[1]);
    int N, block, nc;
    ll shift;
    if (!(f >> N >> block >> shift >> nc) || N < 4 || N > 8192 || N%2 ||
        (block != 0 && block != 1) || shift >= (1LL<<55) ||
        shift <= -(1LL<<55) || (propose ? shift > 0 : shift < 0) ||
        nc < 0 || nc > 4096 || (!block && nc)) return 2;
    const int n = N/2;
    vector<ll> w(N+1), W(n+1), d(N+1);
    auto read = [&](vector<ll>& v, ll lim) {
        for (ll& x : v) if (!(f >> x) || x < -lim || x > lim) return false;
        return true;
    };
    if (!read(w,1LL<<55) || !read(W,1LL<<55) || !read(d,1LL<<55) || W[n]) return 2;
    for (int i=0; i<n; ++i) if (d[i] != d[N-i]) return 2;
    vector<Cut> cuts(nc);
    for (auto& c : cuts) {
        c.p.resize(n); c.q.resize(n);
        if (!(f >> c.bits) || c.bits < 1 || c.bits > 124 ||
            !read(c.p,1LL<<61) || !read(c.q,1LL<<61)) return 2;
        U p=0, q=0;
        for (int i=0; i<n; ++i) {
            p=std::max(p,mag(c.p[i])); q=std::max(q,mag(c.q[i]));
        }
        // Each signed sum of products has magnitude <= 2^123. Rounding
        // adds at most 2^123 before shifting, in unsigned 128 bits. Bound
        // each rounded entry so the sum of <=4096 cuts fits easily in I.
        if (rounded_abs(2*p*q,c.bits) >= (U(1)<<60)) return 2;
    }
    f >> std::ws;
    if (f.peek() != std::char_traits<char>::eof()) return 2;
    auto H = [&](int i, int j) {
        int a = std::max(std::min(i,N-i),std::min(j,N-j));
        return (i==j ? d[i] : 0) - w[std::abs(i-j)] + (((i<n)==(j<n)) ? W[a] : -W[a]);
    };

    vector<ll> A(row(n));
    vector<long double> M(row(n));
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
        I a = H(i,j) - (i==j ? shift : 0);
        if (block) {
            a += H(i,N-j) - 2*H(i,n) - 2*H(n,j) + 2*H(n,n);
            for (const auto& c : cuts) {
                I s = I(c.p[i])*c.q[j] + I(c.q[i])*c.p[j];
                I v = I(rounded_abs(mag(s),c.bits));
                a -= s < 0 ? -v : v;
            }
        } else a -= H(i,N-j);
        if (mag(a) >= (U(1)<<60)) { std::cout << "MATRIX_RANGE\n"; return 1; }
        A[row(i)+j] = ll(a);
        M[row(i)+j] = static_cast<long double>(a);
    }

    // Untrusted floating-point candidate followed by exact verification.
    for (int j=0; j<n; ++j) {
        long double *rj = &M[row(j)];
        long double s = rj[j];
        for (int k=0; k<j; ++k) s -= rj[k]*rj[k];
        if (!(s>0)) {
            if (!propose) { std::cout << "CHOL_FAIL pivot " << j << '\n'; return 1; }
            // Negating the projection onto the previous columns leaves
            // just the Schur-complement pivot. Python validates the vector.
            vector<long double> y(j+1);
            y[j] = 1;
            long double mx = 1;
            for (int i=j-1; i>=0; --i) {
                long double t = -rj[i];
                for (int k=i+1; k<j; ++k) t -= M[row(k)+i]*y[k];
                y[i] = t/M[row(i)+i];
                if (!std::isfinite(y[i])) return 1;
                mx = std::max(mx, std::fabs(y[i]));
            }
            std::cout << "NEGATIVE_CANDIDATE";
            for (long double x : y) std::cout << ' ' << std::llround((x/mx)*0x1p40L);
            std::cout << '\n';
            return 0;
        }
        const long double root = std::sqrt(s);
        rj[j] = root;
        #pragma omp parallel for schedule(static)
        for (int i=j+1; i<n; ++i) {
            long double *ri = &M[row(i)];
            long double t = ri[j];
            for (int k=0; k<j; ++k) t -= ri[k]*rj[k];
            ri[j] = t/root;
        }
    }
    if (propose) { std::cout << "NO_NEGATIVE_PIVOT\n"; return 0; }
    vector<ll> T(row(n));
    for (size_t k=0; k<T.size(); ++k) {
        long double v = std::ldexp(M[k],30);
        if (!(std::fabs(v)<0x1p56L)) return 1;
        T[k] = std::llround(v);
        if (mag(T[k]) >= (U(1)<<56)) return 1;
    }
    vector<long double>().swap(M);
    // |T_ij| < 2^56, n <= 2^12, |A_ij| < 2^60. In E = 2^60 A - T T^T,
    // the dot product is < 2^124 and |E_ij| < 2^125. Unsigned row sums in
    // units of 2^-16, rounded UP, then fit in 94 bits, including ceilings.
    vector<vector<U>> partial(omp_get_max_threads(),vector<U>(n));
    #pragma omp parallel for schedule(dynamic,8)
    for (int i=0; i<n; ++i) {
        auto& sums = partial[omp_get_thread_num()];
        const ll* ti = &T[row(i)];
        for (int j=0; j<=i; ++j) {
            const ll* tj = &T[row(j)];
            I g=0;
            for (int k=0; k<=j; ++k) g += I(ti[k])*tj[k];
            I e = I(A[row(i)+j])*(I(1)<<60) - g;
            U c = (mag(e)+((U(1)<<44)-1))>>44;
            sums[i] += c;
            if (i!=j) sums[j] += c;
        }
    }
    U mx=0;
    for (int i=0; i<n; ++i) {
        U sum=0;
        for (const auto& v : partial) sum+=v[i];
        mx=std::max(mx,sum);
    }
    U rho=(mx+65535)>>16;
    if (rho > U(shift)) { std::cout << "RESIDUAL_HUGE\n"; return 1; }
    std::cout << "FACTOR_OK " << ll(rho) << '\n';
}
'''


def run_psd(exe, data, N, base_tables, block, cuts, shift, *args):
    require(abs(shift) < 1 << 55, 'integer rounding budget exceeds the verifier range')
    with data.open('w') as stream:
        print(N, block, shift, len(cuts), file=stream)
        for arr in base_tables:
            print(*arr, file=stream)
        for bits, p, q in cuts:
            print(bits, file=stream)
            print(*p, file=stream)
            print(*q, file=stream)
    return subprocess.run([str(exe), str(data), *args], capture_output=True, text=True)


def replay(exe, data, N, base_tables, block, cuts, entry_error):
    # Matrix perturbation has spectral norm bounded by its max absolute row
    # sum. The exact residual proves A >= -rho I. Because the input shift is
    # applied directly to each BLOCK's diagonal, exact E >=
    # (shift - rho - rounding_budget) I / S.
    budget = ceil((N//2)*entry_error)
    shift = budget + HEADROOM
    run = run_psd(exe, data, N, base_tables, block, cuts, shift)
    result = run.stdout.split()
    require(run.returncode == 0 and len(result) == 2 and result[0] == 'FACTOR_OK',
            f'{"even" if block else "odd"} PSD replay failed: '
            f'{run.stdout.strip() or run.stderr.strip() or f"exit {run.returncode}"}')
    rho = int(result[1])
    require(0 <= rho <= shift-budget, 'diagonal shift does not cover data rounding and factor residual')
    return dict(rounding_budget=budget, shift=shift, residual_rho=rho)


def quadratic_upper(y, N, tables, block, cuts, entry_error):
    """Exact upper bound on S*y^T H_block*y from rounded tables."""
    w, W, d = tables
    L = N//2
    nz = [(i, x) for i, x in enumerate(y) if x]
    value = 0
    for idx, (i, x) in enumerate(nz):
        for k in range(idx+1):
            j, v = nz[k]
            a = -w[i-j]
            if block:
                a += 2*(d[L]-w[0]+w[L-i]+w[L-j]) - w[N-i-j]
            else:
                a += w[N-i-j] + 2*W[i]
            if i == j:
                value += (a+d[i])*x*x
            else:
                value += 2*a*x*v
    # Use the dyadic products before entry rounding. The existing error
    # bound includes that extra rounding, so remains conservative here.
    for bits, p, q in cuts:
        py = sum(p[i]*x for i, x in nz)
        qy = sum(q[i]*x for i, x in nz)
        value -= Fr(2*py*qy, 1 << bits)
    return value + entry_error * sum(abs(x) for x in y)**2


def diagonal_control(exe, data, leaf, base_tables, delta, cuts, err, scale):
    N = leaf.N
    tables = (*base_tables[:2], diagonal_table(interpolate([scale*d for d in delta], N//2)))
    for block, updates, error in ((1, cuts, EVEN_ERROR+err), (0, [], Fr(ODD_ERROR))):
        # Add a small ridge only for proposing the vector, so a zero pivot
        # need not stop the search before reaching a negative direction.
        run = run_psd(exe, data, N, tables, block, updates,
                      -(ceil((N//2)*error)+HEADROOM), 'witness')
        result = run.stdout.split()
        if run.returncode == 0 and result and result[0] == 'NEGATIVE_CANDIDATE':
            y = list(map(int, result[1:]))
            require(0 < len(y) <= N//2, 'invalid diagonal-control witness length')
            upper = quadratic_upper(y, N, tables, block, updates, error)
            if upper < 0:
                return dict(path=leaf.address, scale=str(scale),
                            block='even' if block else 'odd', scaled_quadratic_upper=str(upper))
    raise InvalidProof('diagonal control found no exact negative witness on the first leaf; '
                       'try a smaller scale or --skip-diagonal-control if inapplicable')


def verify_one(args):
    i, leaf, params, planes, target, exe, tmp, scale, threads = args
    omega, delta, lam = params
    data = tmp / f'tables-{i}.txt'
    old_env = os.environ.get('OMP_NUM_THREADS')
    os.environ['OMP_NUM_THREADS'] = str(threads)
    try:
        arithmetic = {}
        bound, base_tables = continuum(leaf.N, omega, delta, arithmetic)
        require(bound > target, f'bound {bound} does not strictly exceed target {target}')
        cuts, err = rank2_tables(planes, leaf, lam)
        odd = replay(exe, data, leaf.N, base_tables, 0, [], Fr(ODD_ERROR))
        even = replay(exe, data, leaf.N, base_tables, 1, cuts, EVEN_ERROR+err)
        control = None if scale is None else diagonal_control(exe, data, leaf, base_tables, delta, cuts, err, scale)
    except (OSError, ValueError) as exc:
        raise InvalidProof(f'leaf {leaf.address} ({leaf.cert}): {exc}') from exc
    finally:
        if old_env is None: os.environ.pop('OMP_NUM_THREADS',None)
        else: os.environ['OMP_NUM_THREADS'] = old_env
        data.unlink(missing_ok=True)
    return dict(path=leaf.address, cert=leaf.cert, N=leaf.N, G=len(delta)-1,
                pad=str(leaf.pad), bound=str(bound), arithmetic=arithmetic, odd=odd, even=even), control


def verify(manifest, target, controls, control_scale=Fr(0), jobs=1):
    require(type(jobs) is int and 1 <= jobs <= 16, 'jobs must be in [1,16]')
    if controls and control_scale is not None:
        require(0 <= control_scale < 1, 'control diagonal scale must be in [0,1)')
    doc = json.loads(manifest.read_text(), object_pairs_hook=unique_object)
    planes, leaves = parse_tree(doc)
    if controls:
        missing_leaf_controls(doc, leaves[0])
    base = manifest.resolve().parent
    prepared = []
    # Check every required file and its schema before doing expensive PSD work.
    for leaf in leaves:
        try:
            path = (base/leaf.cert).resolve()
            require(path.is_relative_to(base), 'certificate file must stay inside the proof directory')
            prepared.append(parse_cert(path.read_text(), leaf))
        except (OSError, ValueError) as err:
            raise InvalidProof(f'leaf {leaf.address} ({leaf.cert}): {err}') from err

    receipts = []
    lowest = None
    diagonal = 'skipped'
    with tempfile.TemporaryDirectory() as tmp:
        src, exe, data = (Path(tmp)/p for p in ('psd.cpp', 'psd', 'tables.txt'))
        src.write_text(PSD_CPP)
        subprocess.run(['g++', '-O2', '-std=c++17', '-fopenmp', '-o', str(exe), str(src)], check=True)
        total_threads = int(os.environ.get('OMP_NUM_THREADS', min(8,len(os.sched_getaffinity(0)))))
        jobs = min(jobs, len(leaves), max(1,total_threads))
        def tasks():
            for i,(leaf,params) in enumerate(zip(leaves,prepared)):
                # Send just the planes needed by this leaf, with local numbering.
                used = list(dict.fromkeys(k for k,_,_ in leaf.cuts)); remap = {k:j for j,k in enumerate(used)}
                local = Leaf(leaf.address,tuple((remap[k],l,r) for k,l,r in leaf.cuts),leaf.cert,leaf.N,leaf.pad)
                yield (i, local, params, [planes[k] for k in used], target, exe, Path(tmp),
                       control_scale if i==0 and controls else None, max(1,total_threads//jobs))
        if jobs==1:
            results = list(map(verify_one,tasks()))
        else:
            with ProcessPoolExecutor(max_workers=jobs) as pool: results = list(pool.map(verify_one,tasks()))
        require(len(results)==len(leaves), 'not every leaf returned a proof')
        for leaf,(record,control) in zip(leaves,results):
            require(record['path']==leaf.address, 'incorrect verification result order')
            receipts.append(record)
            bound = Fr(record['bound']); lowest = bound if lowest is None else min(lowest,bound)
            if control is not None: diagonal = control
    result = dict(target=str(target), lower_bound=str(lowest), psd_unit=f'1/{S}',
                  manifest_sha256=hashlib.sha256(manifest.read_bytes()).hexdigest(),
                  leaves=receipts, missing_leaf_controls='rejected' if controls else 'not run')
    if controls:
        result['diagonal_control'] = diagonal
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('proof', nargs='?', default='proof.json', type=Path)
    parser.add_argument('--target', default=str(TARGET), help='exact rational threshold')
    parser.add_argument('--receipt', type=Path, help='write the complete exact JSON receipt here')
    parser.add_argument('--jobs', type=int, default=1, help='parallel leaf workers; divide OMP_NUM_THREADS among them')
    parser.add_argument('--controls', action='store_true',
                        help='test rejection of a deleted/null leaf and a weakened diagonal')
    diagonal = parser.add_mutually_exclusive_group()
    diagonal.add_argument('--control-diagonal-scale', help='exact factor in [0,1) (default: 0)')
    diagonal.add_argument('--skip-diagonal-control', action='store_true',
                          help='with --controls, run only the missing-leaf tests')
    args = parser.parse_args()
    if not args.controls and (args.skip_diagonal_control or args.control_diagonal_scale is not None):
        parser.error('diagonal-control options require --controls')
    try:
        scale = None if args.skip_diagonal_control else rat(
            '0' if args.control_diagonal_scale is None else args.control_diagonal_scale)
        receipt = verify(args.proof, rat(args.target), args.controls, scale, args.jobs)
    except (ValueError, OSError, RecursionError, subprocess.CalledProcessError) as exc:
        print(f'REJECTED: {exc}', file=sys.stderr)
        return 1
    text = json.dumps(receipt, indent=2)+'\n'
    if args.receipt:
        args.receipt.write_text(text)
    else:
        print(text,end='')
    floor = Fr(receipt['lower_bound'])*10**12
    p = floor.numerator // floor.denominator
    print(f'VERIFIED: {len(receipt["leaves"])} leaves; C_5 >= {p//10**12}.{p%10**12:012d} (rounded down); target {args.target} cleared strictly.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
