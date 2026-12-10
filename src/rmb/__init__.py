import math

from importlib.metadata import version
from . import _core

def rmb(r: int, km: list[int], kp: list[int], c: list[int], method: str = "dynamic", type: bool = True) -> int :
    """Count lattice points of a Manhattan ball in a bounded rectangular grid.

    Counts the number of points in the grid G = {-km_1, ..., kp_1} x ... x {-km_d, ..., kp_d} satisfying sum_i |u_i - c_i| <= r, i.e. the size |B(c | r, G)|.

    Arguments:
        r: Radius of the Manhattan ball.
        km: Lower extents k^- = (km_1, ..., km_d).
        kp: Upper extents k^+ = (kp_1, ..., kp_d).
        c: A point of the grid.
        method: The counting method,
            - "bruteforce" (or "bf"): enumerate every grid point, exponential in the grid size.
            - "exact" (or "ext"): exact inclusion-exclusion formula, O(d * 3^d) time-complexity.
            - "dynamic" (or "dp"): exact inclusion-exclusion formula, O(d * r) time-complexity and O(r) memory-complexity, found using dynamic programming.
        type: Should the terms be grouped? NB: when 'method' == "bruteforce", this term is ignored.

    Returns:
        An exact count of the number of points, as an 'int'.

    Raises:
        ValueError: if the arguments are invalid.
        OverflowError: if the count may not fit in 64 bits (i.e. min(D(d, r), |G|) >= 2**64).
    """

    ##
    #
    PRECISION = 63
    UPPER_BOUND_GENENRAL = 2**PRECISION - 1

    ##
    #
    d = len(km)
    if d < 1 :
        raise ValueError(
            f"'d = len(km)' = {d}, but d must be >= 1."
        )
    elif d > PRECISION :
        raise ValueError(
            f"'d' = {d}, but 'd' must be <= 63 ('d' is stored as a uint64_t in the C++ code and computes '1 << d', which is undefined for 'd' >= {PRECISION + 1})."
        )

    #
    if (len(km) != d) or (len(kp) != d) or (len(c) != d) :
        raise ValueError(
            f"'len(km)' = {len(km)}, 'len(kp)' = {len(kp)}, 'len(c)' = {len(c)}, but all must equal 'd' = {d}."
        )

    ##
    #
    if r < 0 :
        raise ValueError(
            f"r = {r}, but r must be >= 0 (r is a radius)."
        )

    #
    if r > UPPER_BOUND_GENENRAL :
        raise ValueError(
            f"'r' = {r}, but 'r' must be <= 2**{PRECISION} - 1 = {UPPER_BOUND_GENENRAL} ('r' is stored as an int64_t in the C++ code)."
        )

    ##
    #
    if any(k < 0 for k in km) :
        raise ValueError(
            f"'km' = {km}, but all entries must be >= 0 ('km' is stored as a uint64_t in the C++ code)."
        )

    if any(k < 0 for k in kp) :
        raise ValueError(
            f"'kp' = {kp}, but all entries must be >= 0 ('kp' is stored as a uint64_t in the C++ code)."
        )

    #
    if any(k > UPPER_BOUND_GENENRAL for k in km) :
        raise ValueError(
            f"'km' = {km}, but all entries must be <= 2**{PRECISION} - 1 = {UPPER_BOUND_GENENRAL} ('km' is stored as a uint64_t in the C++ code)."
        )

    if any(k > UPPER_BOUND_GENENRAL for k in kp) :
        raise ValueError(
            f"'kp' = {kp}, but all entries must be <= 2**{PRECISION} - 1 = {UPPER_BOUND_GENENRAL} ('kp' is stored as a uint64_t in the C++ code)."
        )

    #
    UPPER_BOUND_K = (UPPER_BOUND_GENENRAL - d) // (2 * d)
    if any(k > UPPER_BOUND_K for k in km) :
        raise ValueError(
            f"'km' = {km}, but all entries must be <= K(d) = {UPPER_BOUND_K} for 'd' = {d} (to avoid overflow in the C++ code)."
        )

    if any(k > UPPER_BOUND_K for k in kp) :
        raise ValueError(
            f"'kp' = {kp}, but all entries must be <= K(d) = {UPPER_BOUND_K} for 'd' = {d} (to avoid overflow in the C++ code)."
        )

    ##
    #
    if any(c[i] < -km[i] for i in range(d)) :
        raise ValueError(
            f"'c' = {c}, but every 'c[i]' must be >= -'km[i]' ('c' must lie inside the grid)."
        )

    if any(c[i] > kp[i] for i in range(d)) :
        raise ValueError(
            f"'c' = {c}, but every 'c[i]' must be >= -'kp[i]' ('c' must lie inside the grid)."
        )

    ##
    #
    UPPER_BOUND_COUNT = 2**64
    md = sum(max(km[i] + c[i], kp[i] - c[i]) for i in range(d))
    r_adj = min(r, md)

    size_grd = math.prod(km[i] + kp[i] + 1 for i in range(d))
    size_bll = sum(2**i * math.comb(d, i) * math.comb(r_adj, i) for i in range(min(d, r_adj) + 1))
    size_bnd = min(size_bll, size_grd)
    if size_bnd >= UPPER_BOUND_COUNT :
        raise OverflowError(
            f"min(D(d, r), |G|) = {size_bnd}, but the ball size must be < 2**64 (to avoid overflow in the C++ code)."
        )

    ##
    #
    if method == "b" or method == "bf" or method == "bruteforce" :
        count = _core.bruteforce(d, r, km, kp, c)
    elif method == "e" or method == "ext" or method == "exact":
        if type :
            count = _core.exact_grp(d, r, km, kp, c)
        else :
            count = _core.exact(d, r, km, kp, c)
    elif method == "d" or method == "dp" or method == "dynamic":
        if type :
            count = _core.dp_grp(d, r, km, kp, c)
        else :
            count = _core.dp(d, r, km, kp, c)
    else :
        raise ValueError(
            f"'method' only takes the values: 'bruteforce' (or 'bf'), 'exact' (or 'ext'), and 'dynamic' (or 'dp'); got the value '{method}'"
        )

    ##
    #
    return count

__version__ = version("rmb")
__all__ = ["rmb"]

