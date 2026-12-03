#!/usr/bin/env python3
"""Verify a rational step-function upper bound for Erdős minimum overlap C_5."""

import argparse
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import random
import re

HERE = Path(__file__).resolve().parent
PLACES = 20
STAMP_FORMAT = "%Y-%m-%dT%H:%M:%SZ"


def validate(n, d, weights):
    if n < 1 or d < 1:
        raise ValueError("N and D must be positive")
    if len(weights) != n:
        raise ValueError(f"expected {n} weights, got {len(weights)}")
    if any(not 0 <= w <= d for w in weights):
        raise ValueError("weight outside [0, D]")
    if 2 * sum(weights) != n * d:
        raise ValueError("weights do not sum exactly to N*D/2")


def parse_witness(raw):
    tokens = raw.split()
    if len(tokens) < 2 or any(not re.fullmatch(rb"[0-9]+", t) for t in tokens):
        raise ValueError("expected N D followed by N unsigned decimal integers")
    n, d, *weights = map(int, tokens)
    validate(n, d, weights)
    return n, d, weights


def signed_coefficients(d, weights):
    """Exact coefficients A_k for k = 1-N, ..., N-1 on a validated vector."""
    n = len(weights)
    # The coefficient of x**(N-1+k) in reverse(w) * (D-w) is A_k.
    # Every coefficient is in [0, N*D**2]. Use a byte radix strictly larger
    # than that bound, so integer multiplication cannot carry between lags.
    width = ((n * d * d).bit_length() + 7) // 8
    a = b"".join(w.to_bytes(width, "little") for w in reversed(weights))
    b = b"".join((d - w).to_bytes(width, "little") for w in weights)
    size = (2 * n - 1) * width
    product = int.from_bytes(a, "little") * int.from_bytes(b, "little")
    packed = product.to_bytes(size, "little")
    return [int.from_bytes(packed[i:i + width], "little")
            for i in range(0, size, width)]


def continuum_bound(n, d, coefficients):
    """Return the exact supremum of the witness and all maximizing grid lags.

    Put s=2/N, and extend the bin arrays h and q=1-h separately by zero
    outside [0,2]. For t=(k+r)s, 0 <= r <= 1, bin i pairs with bin i+k
    over length (1-r)s and with bin i+k+1 over length rs. Thus the overlap
    integral equals s/D**2 times ((1-r)*A_k + r*A_{k+1}), taking A_±N=0.
    The endpoint shifts ±2 have zero overlap. Any interval between grid
    points is bounded by its endpoints, and all interior grid shifts are
    in the allowed open domain. Nonnegative overlaps then give exactly
    (2/N)*max(A_k)/D**2, even if the endpoints tie.
    """
    if len(coefficients) != 2 * n - 1 or any(c < 0 for c in coefficients):
        raise ArithmeticError("expected every signed interior coefficient, nonnegative")
    peak = max(coefficients)
    lags = [k for k, c in enumerate(coefficients, 1 - n) if c == peak]
    return Fraction(2 * peak, n * d * d), lags


def decimal_ceiling(value):
    scale = 10**PLACES
    units = (value.numerator * scale + value.denominator - 1) // value.denominator
    whole, decimals = divmod(units, scale)
    return f"{whole}.{decimals:0{PLACES}d}"


def certificate_for(raw):
    n, d, weights = parse_witness(raw)
    bound, lags = continuum_bound(n, d, signed_coefficients(d, weights))
    return {
        "N": n,
        "D": d,
        # Decimal strings preserve the integers in JSON readers using binary64.
        "upper_bound": {"numerator": str(bound.numerator), "denominator": str(bound.denominator)},
        "decimal_upper_bound_20dp": decimal_ceiling(bound),
        "worst_case_lags": lags,
        "witness_sha256": hashlib.sha256(raw).hexdigest(),
    }


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON field: {key}")
        result[key] = value
    return result


def verify_certificate(expected, claimed):
    if not isinstance(claimed, dict):
        raise ValueError("certificate must be a JSON object")
    fields = set(expected) | {"verified_at_utc"}
    if claimed.keys() != fields:
        raise ValueError("certificate fields do not match the expected format")
    stamp = claimed["verified_at_utc"]
    if not isinstance(stamp, str) or not re.fullmatch(
        r"[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z", stamp
    ):
        raise ValueError("missing or malformed UTC verification timestamp")
    datetime.strptime(stamp, STAMP_FORMAT)
    for key, value in expected.items():
        # Python numeric equality alone accepts JSON booleans and floats as ints.
        if json.dumps(claimed[key], sort_keys=True) != json.dumps(value, sort_keys=True):
            raise ValueError(f"certificate mismatch: {key}")


def self_test():
    def check(condition, label):
        if not condition:
            raise ArithmeticError(f"self-test failed: {label}")

    def reject(fn, expected_message):
        try:
            fn()
        except ValueError as exc:
            check(expected_message in str(exc), f"unexpected rejection: {exc}")
        else:
            raise ArithmeticError(f"self-test accepted invalid input: {expected_message}")

    for raw, error in [(b"2 4 1 2", "sum exactly"), (b"2 4 5 0", "outside"),
                       (b"2 4 2", "expected 2 weights"), (b"2 0 0 0", "positive"),
                       (b"2 4 2.0 2", "unsigned decimal integers")]:
        reject(lambda: parse_witness(raw), error)

    raw = b"2 4\n2 2\n"
    expected = certificate_for(raw)
    claim = dict(expected, verified_at_utc="2026-01-01T00:00:00Z")
    verify_certificate(expected, claim)
    # Transfer two units rather than losing mass. This feasible perturbation
    # increases the maximum from 1/2 to 1 and has signed maximizer -1.
    raised = certificate_for(b"2 4\n0 4\n")
    check(expected["upper_bound"] == {"numerator": "1", "denominator": "2"}, "base bound")
    check(raised["upper_bound"] == {"numerator": "1", "denominator": "1"}, "raised bound")
    check(raised["worst_case_lags"] == [-1], "signed maximizer")
    stale = dict(claim, witness_sha256=raised["witness_sha256"])
    reject(lambda: verify_certificate(raised, stale), "mismatch: upper_bound")
    reject(lambda: verify_certificate(certificate_for(raw + b"\n"), claim), "mismatch: witness_sha256")
    reject(lambda: json.loads('{"N":1,"N":2}', object_pairs_hook=unique_object), "duplicate JSON field")
    check(decimal_ceiling(Fraction(1, 3)) == "0.33333333333333333334", "upward rounding")
    check(decimal_ceiling(Fraction(1, 2)) == "0.50000000000000000000", "no rounding on grid")

    rng = random.Random(0)
    cases = [(1, [0, 1]), (4, [0, 0, 4, 4]), (2, [1]),
             (2, [1, 0, 2, 0, 2, 1]), (8, [4] * 4), (1 << 41, [0, 1 << 41])]
    for n in range(2, 18):
        d = rng.randrange(1, 1000) * 2
        w = [d // 2] * n
        for _ in range(3 * n):
            i, j = rng.sample(range(n), 2)
            amount = rng.randrange(min(w[i], d - w[j]) + 1)
            w[i] -= amount
            w[j] += amount
        cases.append((d, w))
    for d, w in cases:
        n = len(w)
        validate(n, d, w)
        coeffs = signed_coefficients(d, w)
        naive = [0] * (2 * n - 1)
        for i, wi in enumerate(w):
            for j, wj in enumerate(w):
                naive[n - 1 + j - i] += wi * (d - wj)
        check(coeffs == naive, f"naive convolution, N={n}, D={d}")

        # Independently integrate each pair's interval intersection at every
        # quarter-bin shift, including grid shifts and the zero-overlap endpoints.
        padded = [0, *coeffs, 0]
        for step in range(-4 * n, 4 * n + 1):
            exact = sum(wi * (d - wj) * max(0, 4 - abs(4 * (j - i) - step))
                        for i, wi in enumerate(w) for j, wj in enumerate(w))
            k, r = divmod(step, 4)
            interpolated = (4 - r) * padded[k + n]
            if r:
                interpolated += r * padded[k + n + 1]
            check(exact == interpolated, f"continuum interpolation, N={n}, t={step}/(2N)")
        bound, lags = continuum_bound(n, d, coeffs)
        grid = [Fraction(2 * c, n * d * d) for c in naive]
        check(bound == max(grid), "exact maximum")
        check(lags == [k for k, v in enumerate(grid, 1 - n) if v == bound], "maximizing grid lags")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--witness", type=Path, default=HERE / "witness.txt")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--certificate", type=Path, default=HERE / "certificate.json")
    mode.add_argument("--emit-certificate", action="store_true",
                      help="print a freshly verified witness's certificate JSON to stdout")
    parser.add_argument("--self-test", action="store_true", help="also run deterministic regression tests")
    args = parser.parse_args()
    try:
        if args.self_test:
            self_test()
        expected = certificate_for(args.witness.read_bytes())
        if args.emit_certificate:
            expected["verified_at_utc"] = datetime.now(timezone.utc).strftime(STAMP_FORMAT)
            print(json.dumps(expected, indent=2))
        else:
            claimed = json.loads(args.certificate.read_text(encoding="utf-8"), object_pairs_hook=unique_object)
            verify_certificate(expected, claimed)
            bp = expected["upper_bound"]
            print(f"PASS: N={expected['N']}, D={expected['D']}, "
                  f"C_5 <= {bp['numerator']}/{bp['denominator']} <= {expected['decimal_upper_bound_20dp']}")
            print(f"Maximizing grid lags (k): {expected['worst_case_lags']}")
            if args.self_test:
                print("PASS: deterministic self-test (naive, fractional shifts, negative controls)")
    except (OSError, ValueError, ArithmeticError) as exc:
        parser.exit(1, f"FAIL: {exc}\n")


if __name__ == "__main__":
    main()
