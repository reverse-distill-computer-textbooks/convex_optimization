"""Project small vectors onto a constant-mass simplex; exact finite test oracle."""
from itertools import product
from math import isfinite


def project(v, mass):
    if not v or not all(map(isfinite, v)) or not isfinite(mass) or mass <= 0:
        raise ValueError("expected a nonempty finite vector and positive mass")
    prefix, threshold = 0.0, None
    for k, value in enumerate(sorted(v, reverse=True), 1):
        prefix += value
        candidate = (prefix - mass) / k
        if value > candidate:
            threshold = candidate
        else:
            break
    if threshold is None:
        raise ValueError("input outside the demo's numerical range")
    return [max(a - threshold, 0.0) for a in v], threshold


def exhaustive(v, mass):
    """Use integer inequalities; return coordinates as integer numerators / count."""
    for mask in range(1, 1 << len(v)):
        active = [bool(mask & (1 << i)) for i in range(len(v))]
        count = sum(active)
        num = sum(a for a, b in zip(v, active, strict=True) if b) - mass
        res = [a * count - num for a in v]
        if all((q > 0) == b for q, b in zip(res, active, strict=True)):
            return [max(q, 0) / count for q in res]
    raise AssertionError("no feasible support")


def test():
    cases = 0
    for n in range(1, 6):
        for v in product(range(-2, 3), repeat=n):
            for mass in (1, 2, 3):
                x, theta = project(v, mass)
                expected = exhaustive(v, mass)
                assert abs(sum(x) - mass) < 2e-13 and min(x) >= 0
                for a, z, e in zip(v, x, expected, strict=True):
                    mu = max(theta - a, 0)
                    assert abs(z - a + theta - mu) < 2e-13
                    assert z * mu < 2e-13 and abs(z - e) < 2e-13
                cases += 1
    assert project((1., 0., -1.), 1.) == ([1., 0., 0.], 0.)
    for v, mass in [((), 1), ((2,), 0), ((float("nan"),), 1)]:
        try:
            project(v, mass)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid fixture accepted")
    print(f"{cases} oracle and KKT checks, one threshold tie, three input guards passed")


if __name__ == "__main__":
    test()
