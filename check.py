"""Test the inequalities of the paper on random signs in small dimension. No proof uses this program."""
import itertools
import math

import numpy as np

C = 2 / math.log(2)
C_LTF = 8.937
rng = np.random.default_rng(20261230)


def points(n):
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)))[:, ::-1]  # bit j of the row index is x_j


def spectrum(values):
    """Fourier coefficients, indexed by the bit mask of the set."""
    a = values.astype(float).copy()
    step = 1
    while step < a.size:
        a = a.reshape(-1, 2 * step)
        low, high = a[:, :step].copy(), a[:, step:].copy()
        a[:, :step], a[:, step:] = low + high, high - low
        a = a.reshape(-1)
        step *= 2
    return a / a.size


def entropy(p):
    p = p[p > 1e-15]
    return float(-(p * np.log2(p)).sum())


def stats(values):
    p = spectrum(values) ** 2
    masks = np.arange(p.size)
    n = p.size.bit_length() - 1
    infl = [float(p[(masks >> i) & 1 == 1].sum()) for i in range(n)]
    return p, entropy(p), infl


def projected_entropy(p, a_mask):
    q = np.zeros(p.size)
    np.add.at(q, np.arange(p.size) & a_mask, p)
    return entropy(q)


def mean_restricted_entropy(values, a_mask):
    """Average over the other coordinates of the Fourier entropy of the restriction to a_mask."""
    n = values.size.bit_length() - 1
    inside = [i for i in range(n) if a_mask >> i & 1]
    outside = [i for i in range(n) if not a_mask >> i & 1]

    def index(bits, coords):
        return sum((bits >> k & 1) << c for k, c in enumerate(coords))

    total = 0.0
    for fixed in range(1 << len(outside)):
        sub = np.array([values[index(x, inside) | index(fixed, outside)] for x in range(1 << len(inside))])
        total += entropy(spectrum(sub) ** 2)
    return total / (1 << len(outside))


def random_partition(n, k):
    labels = rng.integers(0, k, size=n)
    return [m for m in (sum(1 << i for i in range(n) if labels[i] == j) for j in range(k)) if m]


def random_sign(n):
    bias = rng.uniform(0.05, 0.95)
    return np.where(rng.random(1 << n) < bias, -1.0, 1.0)


worst = {"one coordinate": math.inf, "projection": math.inf, "partition": math.inf, "prefix code": math.inf}
for trial in range(400):
    n = int(rng.integers(2, 8))
    f = random_sign(n)
    p, h, infl = stats(f)
    total = sum(infl)
    if total < 1e-12:
        continue
    full = (1 << n) - 1
    i = int(rng.integers(0, n))
    worst["one coordinate"] = min(worst["one coordinate"], mean_restricted_entropy(f, full ^ (1 << i)) + C * infl[i]
                                  - projected_entropy(p, full ^ (1 << i)))
    a = int(rng.integers(0, full + 1))
    outside = sum(infl[j] for j in range(n) if not a >> j & 1)
    worst["projection"] = min(worst["projection"],
                              mean_restricted_entropy(f, a) + C * outside - projected_entropy(p, a))
    parts = random_partition(n, int(rng.integers(2, 5)))
    weights = [sum(infl[j] for j in range(n) if m >> j & 1) for m in parts]
    restricted = [mean_restricted_entropy(f, m) for m in parts]
    hq = sum(w / total * math.log2(total / w) for w in weights if w > 1e-12)
    worst["partition"] = min(worst["partition"], sum(restricted) + (2 * hq + 4 / math.log(2)) * total - h)
    # Shannon code lengths satisfy Kraft's inequality, so a prefix code with these lengths exists
    lengths = [math.ceil(math.log2(total / w) - 1e-12) if w > 1e-12 else len(parts) + 8 for w in weights]
    if len(parts) > 1:
        worst["prefix code"] = min(worst["prefix code"], sum(restricted)
                                   + C * sum(l * w for l, w in zip(lengths, weights)) - h)
print("smallest slack over random signs:", {k: round(v, 4) for k, v in worst.items()})
assert min(worst.values()) > -1e-9


def threshold(m, n, kind):
    x = points(m + n)
    if kind == "gauss":
        matrix = rng.standard_normal((m, n))
    elif kind == "signs":
        matrix = rng.choice((-1.0, 1.0), size=(m, n))
    else:
        matrix = rng.integers(-3, 4, size=(m, n)).astype(float)
    a = rng.standard_normal(m) * rng.uniform(0, 2)
    b = rng.standard_normal(n) * rng.uniform(0, 2)
    values = ((x[:, :m] @ matrix) * x[:, m:]).sum(axis=1) + x[:, :m] @ a + x[:, m:] @ b
    return np.where(values >= np.quantile(values, rng.uniform(0.02, 0.5)), 1.0, -1.0)


largest = 0.0
for trial in range(1500):
    m, n = int(rng.integers(1, 7)), int(rng.integers(1, 7))
    _, h, infl = stats(threshold(m, n, ("gauss", "signs", "small")[trial % 3]))
    if sum(infl) > 1e-12:
        largest = max(largest, h / sum(infl))
print(f"bilinear thresholds, largest H/I found: {largest:.4f} (bound {C_LTF + C:.4f})")
assert largest < C_LTF + C
print("PASSED")
