"""Exact integration by ordering the free heights and the wired zero vertex."""
from fractions import Fraction as F
from itertools import permutations, product
from math import prod


def box(rows, cols):
    sites = list(product(range(rows), range(cols)))
    edges = []
    for i, j in sites:
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            v = (i + di, j + dj)
            if v not in sites:
                edges.append(((i, j), None))
            elif (i, j) < v:
                edges.append(((i, j), v))
    return sites, edges


def integral(sites, edges, wall=(), charge=None):
    # On each ordering cone the successive gaps are independent exponentials
    # before normalization. None is the wire of fixed height zero.
    charge = charge or {}
    total = F(0)
    for order in permutations([None, *sites]):
        zero = order.index(None)
        if any(order.index(x) < zero for x in wall):
            continue
        rates = []
        for k in range(1, len(order)):
            left = set(order[:k])
            cut = sum((x in left) != (y in left) for x, y in edges)
            if k > zero:
                tilt = sum(charge.get(x, 0) for x in order[k:])
            else:
                tilt = -sum(charge.get(x, 0) for x in left)
            if cut <= tilt:
                raise ValueError("divergent integral")
            rates.append(F(1, cut - tilt))
        total += prod(rates)
    return total


def main():
    for dims in ((1, 1), (1, 2), (2, 2), (2, 3)):
        sites, edges = box(*dims)
        boundary = sum(v is None for _, v in edges)
        z = integral(sites, edges)
        zw = integral(sites, edges, sites)
        faces = []
        for x in sites:
            rest = [v for v in sites if v != x]
            wired = [(a if a != x else None, b if b != x else None)
                     for a, b in edges]
            faces.append(integral(rest, wired, rest) / zw)
        assert sum(faces) == boundary
        # Unit current along the positive first-coordinate axis to the wire.
        lam = F(1, 2)
        mgf = integral(sites, edges, charge={sites[0]: lam}) / z
        limit = (1 - lam**2) ** (-dims[0])
        assert 1 < mgf <= limit
        print(f"{dims}: P(wall)={zw/z}, face_sum={sum(faces)}, "
              f"mgf={float(mgf):.8f}, flow_bound={float(limit):.8f}")


if __name__ == "__main__":
    main()
