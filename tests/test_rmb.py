import itertools
import random

import pytest

from rmb import rmb

EXACT_METHODS = ["bruteforce", "exact", "dynamic"]


def reference_bruteforce(r, km, kp, c):
    grid = itertools.product(*[range(-km[i], kp[i] + 1) for i in range(len(km))])
    return sum(1 for u in grid if sum(abs(ui - ci) for ui, ci in zip(u, c)) <= r)


def reference_dp(r, km, kp, c):
    """Exact count using Python integers: convolve the per-dimension distance distributions, truncated at 'r'."""
    dist = [1]
    for i in range(len(km)):
        a, b = km[i] + c[i], kp[i] - c[i]
        one = [1] + [(j <= a) + (j <= b) for j in range(1, max(a, b) + 1)]
        new = [0] * min(r + 1, len(dist) + len(one) - 1)
        for j, x in enumerate(dist):
            for k, y in enumerate(one):
                if j + k < len(new):
                    new[j + k] += x * y
        dist = new
    return sum(dist)


def random_instances(n, seed=1):
    rng = random.Random(seed)
    for _ in range(n):
        d = rng.randint(1, 5)
        km = [rng.randint(0, 4) for _ in range(d)]
        kp = [rng.randint(0, 4) for _ in range(d)]
        c = [rng.randint(-km[i], kp[i]) for i in range(d)]
        r = rng.randint(0, 12)
        yield r, km, kp, c


def test_readme_example():
    r, km, kp, c = 2, [3, 4, 5, 6, 7, 3], [4, 3, 4, 2, 1, 6], [2, 3, -3, -1, 0, 5]
    for method in EXACT_METHODS:
        assert rmb(r, km, kp, c, method) == 71


@pytest.mark.parametrize("grouped", [True, False])
def test_methods_agree_with_reference(grouped):
    for r, km, kp, c in random_instances(500):
        expected = reference_bruteforce(r, km, kp, c)
        for method in EXACT_METHODS:
            assert rmb(r, km, kp, c, method, grouped) == expected, (method, r, km, kp, c)


@pytest.mark.parametrize("method,grouped", [("exact", True), ("exact", False), ("dynamic", True), ("dynamic", False)])
def test_intermediate_terms_exceed_64_bits(method, grouped):
    d = 13
    assert rmb(208, [0] * d, [16] * d, [0] * d, method, grouped) == 17**d


@pytest.mark.parametrize("method", ["exact", "dynamic"])
def test_count_between_2_63_and_2_64(method):
    km, kp, c = [0] * 16, [15] * 15 + [14], [0] * 16
    expected = 15 * 16**15
    assert 2**63 < expected < 2**64
    assert rmb(239, km, kp, c, method) == expected
    assert rmb(10**9, km, kp, c, method) == expected


@pytest.mark.parametrize("method", ["exact", "dynamic"])
def test_large_count_inside_grid(method):
    km, kp, c, r = [0] * 16, [15] * 15 + [14], [0] * 16, 200
    assert rmb(r, km, kp, c, method) == reference_dp(r, km, kp, c)


@pytest.mark.parametrize("method", ["exact", "dynamic"])
def test_overflow_is_rejected(method):
    d = 20
    with pytest.raises(OverflowError):
        rmb(60, [10**6] * d, [10**6] * d, [0] * d, method)

    with pytest.raises(OverflowError):
        rmb(240, [0] * 16, [15] * 16, [0] * 16, method)

