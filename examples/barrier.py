"""Trace a two-variable LP central path, checking an independent analytic solution."""
from math import hypot, isfinite
from itertools import product


def center(c, t):
    if len(c) != 2 or not all(map(isfinite, c)) or not isfinite(t) or t <= 0:
        raise ValueError("expected two finite costs and a positive finite parameter")
    # Solve for the coordinate with the higher cost, which is at most one half.
    s = t * abs(c[0] - c[1])
    if not isfinite(s):
        raise ValueError("cost difference outside numerical range")
    low, high = 0.0, 0.5
    for _ in range(64):
        u = (low + high) / 2
        # Multiply the derivative by u(1-u)>0 to avoid reciprocal blowup.
        if s*u*(1-u) + 2*u - 1 > 0:
            high = u
        else:
            low = u
    u = (low + high) / 2
    return (u, 1-u) if c[0] >= c[1] else (1-u, u)


def verify(c, t):
    x = center(c, t)
    assert min(x) > 0 and abs(sum(x)-1.0) < 2e-14
    s = t*abs(c[0]-c[1])
    root = 2/(2 + s + hypot(s, 2))
    assert abs(min(x)-root) < 2e-14
    multipliers = [1/(t*z) for z in x]
    n0, n1 = [a-d for a, d in zip(multipliers, c, strict=True)]
    assert abs(n0-n1) < 1e-12
    assert all(abs(z*a-1/t) < 2e-14 for a, z in zip(multipliers, x, strict=True))
    # Take the more conservative of the two numerically inferred dual values.
    nu = max(n0,n1)
    assert min(c) + nu >= -2e-14
    primal = sum(a*z for a, z in zip(c, x, strict=True))
    assert primal >= min(c)-2e-14
    assert abs(primal+nu-2/t) < 1e-12
    return primal


def main():
    count = 0
    for c in product(range(-4,5), repeat=2):
        previous = float("inf")
        for t in (0.125, 0.25, 0.5, 1, 2, 4, 16, 64):
            cost = verify(c, t)
            assert cost <= previous + 2e-14
            previous = cost
            count += 1
    assert center((3,3),16) == (0.5,0.5)
    try:
        center((0,1),0)
    except ValueError:
        pass
    else:
        raise AssertionError("zero barrier scale accepted")
    print(f"{count} path points with feasibility, closed-form and dual-gap checks; two edge checks passed")


if __name__ == "__main__":
    main()
