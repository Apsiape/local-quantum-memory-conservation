"""Line reference model checks. Run python -I -B excursions.py.

Finite interval with left height zero and unrestricted right endpoint.
Compare the actual graph with a weighted walk count for every component.
All computations are integer or rational.
"""
from collections import Counter
from array import array
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from time import monotonic
import json


# Non-uniform tracial microscopic multiplicities of down, flat, up.
WEIGHT = (8, 55, 1)
EDGES = {(1, 1): (2, 0), (2, 0): (1, 1), (2, 1): (1, 2), (1, 2): (2, 1)}


def digits(code, n):
    out = []
    for _ in range(n):
        code, d = divmod(code, 3)
        out.append(d)
    return tuple(out)


def read_label(w):
    # Engine A. Ignore flats. Match brackets literally using a stack.
    unmatched = []
    dry = []
    for i, a in enumerate(w):
        if a == 2:
            unmatched.append(i)
        if a == 0:
            if unmatched:
                unmatched.pop()
            else:
                dry.append(i)
    return tuple(dry), len(unmatched)


def component(seed, n, visited, checks, powers):
    initial = digits(seed, n)
    key = read_label(initial)
    # Keep only 32-bit codes so even a large component cannot build
    # up a Python object per pending labelled configuration.
    queue = array("I", [seed])
    visited[seed] = 1
    count = total = edges = 0
    projections = [Counter() for _ in checks]
    for code in queue:
        w = digits(code, n)
        assert read_label(w) == key
        mass = 1
        labels = {}
        offset = 0
        for j, a in enumerate(w):
            mass *= WEIGHT[a]
            if a == 1:
                labels[j] = offset
            # Number of actual data slots equals the ternary digit.
            offset += a
        assert offset == n-len(key[0])+key[1]
        for sites, coeff in zip(checks, projections):
            if all(i in labels for i in sites):
                coeff[tuple(labels[i] for i in sites)] += mass
        count += 1
        total += mass
        for i in range(n-1):
            pair = w[i:i+2]
            if pair not in EDGES:
                continue
            new = EDGES[pair]
            assert sum(pair) == sum(new)
            target = code + powers[i]*(new[0]-pair[0]+3*(new[1]-pair[1]))
            edges += 1
            if not visited[target]:
                visited[target] = 1
                queue.append(target)
    return key, count, total, projections, edges


@lru_cache(None)
def walks(length, final, marks):
    # Engine B. Nonnegative paths. Track a flat mark at time j by
    # j + current height. No enumeration of local rewrites or words.
    # Entries are unweighted count, weighted mass.
    state = {(0, ()): (1, 1)}
    for j in range(length):
        new = {}
        for (h, path), (count, mass) in state.items():
            for step in ((0,) if j in marks else (-1, 0, 1)):
                if h+step < 0 or abs(h+step-final) > length-j-1:
                    continue
                out = path+((j+h,) if j in marks else ())
                key = h+step, out
                a, b = new.get(key, (0, 0))
                new[key] = a+count, b+mass*WEIGHT[1+step]
        state = new
    return {p: v for (h, p), v in state.items() if h == final}


def predict(n, key, marks):
    dry, final = key
    if set(dry).intersection(marks):
        return {}
    total = {(): (1, 1)}
    left = offset = 0
    for end in dry+(n,):
        height = final if end == n else 0
        length = end-left
        test = tuple(j-left for j in marks if left <= j < end)
        table = walks(length, height, test)
        scale = 1 if end == n else WEIGHT[0]
        total = {line + tuple(i+offset for i in sub): (a*c, b*d*scale)
                 for line, (a, b) in total.items() for sub, (c, d) in table.items()}
        left = end+1
        offset += length
    return total


def exact_text(x):
    # Exact output for very large fractions, without interpreter-wide
    # changes to the decimal conversion limit.
    if max(x.numerator.bit_length(), x.denominator.bit_length()) > 12000:
        return hex(x.numerator)+"/"+hex(x.denominator)
    return str(x)


def audit(n):
    visited = bytearray(3**n)
    checks = [(j,) for j in range(n)] + [(0, n//2, n-1), (n//2-1, n//2)]
    powers = [3**j for j in range(n)]
    components = set()
    words = mass = edge_count = maximum = 0
    kernel = [Fraction(0) for _ in range(n)]
    for seed in range(len(visited)):
        if visited[seed]:
            continue
        key, count, total, projections, edges = component(seed, n, visited, checks, powers)
        assert key not in components
        components.add(key)
        assert (count, total) == predict(n, key, ())[()]
        for sites, hist in zip(checks, projections):
            expected = predict(n, key, sites)
            assert hist == {idx: v[1] for idx, v in expected.items()}
        # Two ways to get a projected single-site covariance. One is
        # the literal graph mass; the other uses only indexed walks.
        ref = projections[n//2]
        ref2 = predict(n, key, (n//2,))
        for j in range(n):
            observed = sum(v * projections[j][k] for k, v in ref.items())
            expected = predict(n, key, (j,))
            other = sum(v[1]*ref2.get(k, (0, 0))[1] for k, v in expected.items())
            assert observed == other
            if observed:
                kernel[j] += Fraction(observed, total*sum(WEIGHT)**n)
        mass += total
        words += count
        edge_count += edges
        maximum = max(maximum, count)
    assert words == 3**n and mass == sum(WEIGHT)**n
    assert edge_count == 4*(n-1)*3**(n-2)
    # For every set of dry steps, the final height ranges from 0 to
    # the length of the last non-dry suffix.
    assert len(components) == 2**(n+1)-1
    assert all(v >= 0 for v in kernel)
    assert sum(kernel) <= 1 and kernel[n//2] > Fraction(1, 2)
    return {"length": n, "components": len(components), "words": words,
            "directed_moves": edge_count, "largest_graph": maximum,
            "central_covariance": exact_text(kernel[n//2]),
            "sum_covariance": exact_text(sum(kernel)), "agreed": True}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    # The third move of a usual Motzkin chain would shift a dry step.
    assert read_label((1, 0)) != read_label((0, 1))
    result = {"engines": ["breadth-first local substitutions and explicit active slots",
                          "conditioned excursions and independent height recursion"],
              "scope": "Open words from zero height, all endpoints, two, three and single-site coefficients",
              "multiplicities": WEIGHT, "dry_shift_negative_control": True,
              "complete": False, "runs": []}
    start = monotonic()
    for n in range(3, 18):
        row = audit(n)
        row["elapsed_s"] = round(monotonic()-start, 3)
        result["runs"].append(row)
        result["complete"] = n == 17
        Path("excursions.run.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
        print(n, row["components"], row["words"], row["elapsed_s"], flush=True)
