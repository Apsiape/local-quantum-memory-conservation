"""Exhaust a finite slice of the perpendicular control construction.
Run python -I -B transverse.py. No dependencies, no stochastic inference.
Engine A moves packed bit planes on a finite lattice. Engine B applies
a single small signed gate by a basis table without running a schedule.
"""
import json
from pathlib import Path
from random import Random
from time import monotonic

WIDTH = 13
# codes 0:3 are the four forward frames Z^p X^q, each paired with its
# true inverse. 4:7 are X,Z on scratch 1 then X,Z on scratch 2.
SPEED = (1, 2, 2, 1)
LEFT = (0, 1, 0, 1)
RIGHT = (2, 3, 2, 3)
# chronological implementation of [LEFT,RIGHT], surrounded by the
# involution that forces a selector using a trip into the past
WORD = (4,) + RIGHT + LEFT + RIGHT[::-1] + LEFT[::-1] + (4,)


def rotate(row, n, size, full):
    j = n % size
    return ((row << j) & full) | (row >> (size-j))


def selector_layers(proposals, d, size, full):
    # No proposal at the outer two columns. Shifts below cannot enable
    # a false interaction through the edge of a row.
    aggregate = 0
    for p in proposals:
        aggregate |= p
    free = ~(aggregate << 1 | aggregate >> 1 | aggregate << 2 | aggregate >> 2)
    live = [p & free for p in proposals]
    a, b, c, e, f, g, h, i = live
    fields = (aggregate & free, a | b | c | e, b | e, c | e, f, g, h, i)
    return {t: tuple(rotate(m, 3*t*WIDTH, size, full) for m in fields)
            for t in range(-d, d)}


def make_context(depth, target):
    nrows = 6*depth+9
    size = WIDTH*nrows
    full = (1 << size)-1
    center = 1 << ((nrows//2)*WIDTH + WIDTH//2)
    rand = Random(907354+73*depth+target*227)
    flags = [rand.getrandbits(size) | rand.getrandbits(size) for _ in range(4)]
    matter = [rand.getrandbits(size) for _ in range(4)]
    selectors = [0]*8
    for row in range(nrows):
        for col in (2, 6, 10):
            displacement = rand.randrange(-1, 2) if col == 6 else 0
            if row == nrows//2 and col == 6:
                displacement = 1  # initially a conflicting proposal
            j = rand.randrange(8)
            selectors[j] |= 1 << (row*WIDTH+col+displacement)
    zero = selector_layers(selectors, depth, size, full)
    for i in range(8):
        selectors[i] &= ~(31*(center >> 2))
    selectors[target] |= center
    one = selector_layers(selectors, depth, size, full)
    assert not (zero[0][0] & center) and (one[0][0] & center)
    changes = [rotate(center, depth*WIDTH*s*(1 if a % 2 else -1), size, full)
               for a, s in enumerate(SPEED)]
    # Four origins plus six relative ray coordinates, and the six local
    # basis bits (two occupancies, two data, two scratch).
    perturb = [(a, center) for a in range(4)]
    perturb.extend((a, center << WIDTH) for a in range(4))
    perturb.extend((a, center >> (2*WIDTH)) for a in (1, 2))
    perturb.extend([(4, center), (4, center << 1), (5, center),
                    (5, center << 1), (6, center), (7, center)])
    assert len(perturb) == 16
    return (size, full, center, (zero, one), changes, flags+matter, perturb)


def engine_a(state, context, depth, word=WORD):
    size, full, _, layers, changes, _, _ = context
    x, y, u, v, anchors, data, scratch, extra = state
    phase = 0
    forced = 0
    for code in word:
        direction = 1 if code % 2 else -1
        t = 0
        for step in (direction, -direction):
            for _ in range(depth):
                if step == -1:
                    t -= 1
                    x = rotate(x, -WIDTH, size, full)
                    y = rotate(y, -2*WIDTH, size, full)
                    u = rotate(u, -2*WIDTH, size, full)
                    v = rotate(v, -WIDTH, size, full)
                on, pairs, z, flip, first_x, first_z, second_x, second_z = layers[forced][t]
                two = first_x | first_z
                control_flip = on & x & y
                if step == -1:
                    scratch ^= control_flip & ~two
                    extra ^= control_flip & two
                live = u & v
                by_first = live & scratch
                by_second = live & extra
                phase ^= (live & scratch & extra & (first_z | second_z)).bit_count() & 1
                scratch ^= by_second & first_x
                extra ^= by_first & second_x
                # Both orientations of a two-cell block. Swap physical
                # slots and apply the forward phase after the frame X,
                # or the backward phase before the inverse frame X.
                bonds = by_first & pairs & (anchors ^ (anchors >> 1))
                right = bonds & anchors
                left = bonds & ~anchors
                phase ^= (z & ((right & (data ^ flip)) |
                               (left & (data >> 1)))).bit_count() & 1
                swap = (data ^ (data >> 1)) & bonds
                data ^= swap | (swap << 1)
                data ^= ((right & flip) << 1) | (left & flip)
                anchors ^= bonds | (bonds << 1)
                if step == 1:
                    scratch ^= control_flip & ~two
                    extra ^= control_flip & two
                    x = rotate(x, WIDTH, size, full)
                    y = rotate(y, 2*WIDTH, size, full)
                    u = rotate(u, 2*WIDTH, size, full)
                    v = rotate(v, WIDTH, size, full)
                    t += 1
            if t == direction*depth:
                if code == 4:
                    forced ^= 1
                else:
                    bits = [x, y, u, v]
                    bits[code] ^= changes[code]
                    x, y, u, v = bits
        assert t == 0
    assert [x, y, u, v] == state[:4] and not forced
    return (anchors, data, scratch, extra, phase)


def engine_b(state, pivot, target):
    # Tuples give (output data, phase bit) for input 0,1. Obtain
    # backward directions by inverting each little signed table.
    tables = (((0, 0), (1, 0)), ((0, 0), (1, 1)),
              ((1, 0), (0, 0)), ((1, 1), (0, 0)))
    anchors, data, first, second = state[4:]
    phase = 0
    if target < 4:
        cells = [int(bool(anchors & (pivot << j))) for j in range(2)]
        if sum(cells) == 1:
            src = cells.index(1)
            old = int(bool(data & (pivot << src)))
            unused = int(bool(data & (pivot << (1-src))))
            table = tables[target]
            if src == 0:
                result, phase = table[old]
            else:
                result = next(x for x in range(2) if table[x][0] == old)
                phase = table[result][1]
            anchors ^= pivot*3
            data = (data & ~(3*pivot)) | (unused*pivot << src) | (result*pivot << (1-src))
    elif target == 4:
        first ^= pivot
    elif target == 5:
        phase = int(bool(first & pivot))
    elif target == 6:
        second ^= pivot
    else:
        phase = int(bool(second & pivot))
    return (anchors, data, first, second, phase)


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    out = {"engines": ["packed 2D controlled signed permutations and full return words",
                       "scalar signed table on only the central gate"],
           "scope": "All 16-bit variations of 10 lane and 6 central basis bits for each fixed background. Vertical period exceeds 6 times the depth.",
           "grid_width": WIDTH, "cases_per_background": 65536, "batches": [], "complete": False}
    begin = monotonic()
    for depth in (2, 5, 11):
        for target in range(8):
            ctx = make_context(depth, target)
            _, _, pivot, _, _, initial, masks = ctx
            state = initial.copy()
            phase = 0
            changed = 0
            for i in range(1 << 16):
                if i:
                    # Gray-code traversal flips each of the 16 independent
                    # variables in turn without redrawing the background.
                    field, bit = masks[(i & -i).bit_length()-1]
                    state[field] ^= bit
                a = engine_a(state, ctx, depth)
                b = engine_b(state, pivot, target)
                assert a == b, (depth, target, i)
                changed += a[:-1] != tuple(state[4:])
                phase += a[-1]
            expected = (0, 16384, 0, 16384, 0, 32768, 0, 32768)[target]
            assert phase == expected
            assert changed == (32768 if target < 4 else (65536 if target in (4, 6) else 0))
            row = {"d": depth, "target": target, "changed": changed, "negative": phase,
                   "agreed": True, "elapsed_s": round(monotonic()-begin, 3)}
            out["batches"].append(row)
            out["complete"] = len(out["batches"]) == 24
            Path("transverse.run.json").write_text(json.dumps(out, indent=2)+"\n", encoding="utf-8")
            print(row, flush=True)


if __name__ == "__main__":
    main()
