"""Exact checks of the partially positive outer-domain comparison in three dimensions."""
from fractions import Fraction
from itertools import product


def submasks(mask):
    sub = mask
    while sub:
        yield sub
        sub = (sub - 1) & mask
    yield 0


def cone_weights(cuts, target=None, tilt=0):
    """Integrate exp(tilt*r_target) over each nonnegative sign sector."""
    weights = [Fraction(1)]
    for mask, cut in enumerate(cuts[1:], 1):
        moves = (mask ^ (1 << i) for i in range(mask.bit_length()) if mask >> i & 1)
        numerator = sum(weights[move] for move in moves)
        rate = cut - (tilt if target is not None and mask >> target & 1 else 0)
        weights.append(numerator / rate)
    return weights


def domain_checks():
    vertices = list(product(range(2), repeat=3))
    size = len(vertices)
    edges = [(i, j) for i, x in enumerate(vertices) for j, y in enumerate(vertices)
             if i < j and sum(abs(a - b) for a, b in zip(x, y)) == 1]
    cuts = [6 * bin(mask).count("1") - 2 * sum((mask >> i & 1) * (mask >> j & 1)
                                           for i, j in edges) for mask in range(1 << size)]
    plain = cone_weights(cuts)
    checks = 0
    smallest = None
    for x in range(size):
        bit = 1 << x
        for tilt in (-1, 1):
            weighted = cone_weights(cuts, x, tilt)
            moments = {}
            for domain in range(1 << size):
                if not domain & bit:
                    continue
                for wall in submasks(domain):
                    if not wall & bit:
                        continue
                    # Choose the negative sites among those with a free sign.
                    free = domain ^ wall
                    numerator = denominator = Fraction(0)
                    for negative in submasks(free):
                        positive = domain ^ negative
                        numerator += weighted[positive] * plain[negative]
                        denominator += plain[positive] * plain[negative]
                    moment = numerator / denominator
                    moments[domain, wall] = moment
                    for j in range(size):
                        if not free >> j & 1:
                            continue
                        smaller = moments[domain ^ (1 << j), wall]
                        gap = tilt * (moment - smaller)
                        assert gap >= 0, (domain, wall, x, tilt, gap)
                        if gap and (smallest is None or gap < smallest):
                            smallest = gap
                        checks += 1
    print(f"Nested-volume Laplace/moment comparisons: {checks}, all passed.")
    print(f"Smallest strictly positive signed difference: {float(smallest):.9g}.")


def folded_weights():
    # Triangle with a pendant vertex tests edges in cycles and pinned/free signs.
    edges = [(0, 1), (1, 2), (0, 2), (2, 3)]
    radii = list(product((1, 2, 3), repeat=4))
    checks = 0
    for wall in range(16):
        signs = [s for s in product((-1, 1), repeat=4)
                 if all(s[i] == 1 for i in range(4) if wall >> i & 1)]
        weight = {}
        for r in radii:
            # Exact density up to a common factor at heights measured in log(2) units.
            energy = [sum(abs(s[i] * r[i] - s[j] * r[j]) for i, j in edges) for s in signs]
            weight[r] = sum(1 << (24 - e) for e in energy)
        for r in radii:
            for i in range(4):
                for j in range(i + 1, 4):
                    if r[i] == 3 or r[j] == 3:
                        continue
                    a = tuple(t + (k == i) for k, t in enumerate(r))
                    b = tuple(t + (k == j) for k, t in enumerate(r))
                    c = tuple(t + (k in (i, j)) for k, t in enumerate(r))
                    assert weight[c] * weight[r] >= weight[a] * weight[b]
                    checks += 1
    print(f"Folded-density lattice inequalities: {checks}, all passed.")


if __name__ == "__main__":
    domain_checks()
    folded_weights()
