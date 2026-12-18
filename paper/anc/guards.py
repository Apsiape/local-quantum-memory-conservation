"""Exhaustion by cut states and cylinder intersection. Python 3.13, -I -B."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError('enable assertions')
base = Path(__file__).resolve().parent
bits = ('00', '01', '10', '11')
refs = {'R'+x for x in bits}
vac = {'.', 'E'}
anchors = {'A', 'W', 'Z'}
plain = {'0', '1', '_', '#'}
flag = {'Fo', 'Fh', 'Fx', 'Fz'}
special = {'[', 'D', 'C+', 'C-', 'P+', 'P-'}
erase = refs | vac
free = {'pass', 'slide', 'pack', 'incident'}
counts = Counter()


def parse(w):
    return tuple(x for x in w if x not in erase)


def tape(a):
    return a.split('@')[-1] in plain | flag


def bare(a):
    return a.split('@')[-1]


def heads(w):
    return [a for a in w if '@' in a]


def slots(w):
    # Identities, left to right, before and after every repartition.
    return ([i for i, a in enumerate(w) if a in anchors],
            [i for i, a in enumerate(w) if a not in anchors],
            [i for i, a in enumerate(w) for _ in range(2-int(a in anchors))])


def form(k, u, v, e):
    assert 1 <= len(u) == len(v) <= 5 and u != v
    assert e in bits and (e == '00' or k == 'terminal')
    assert [a for a in u if a in refs] == [a for a in v if a in refs]
    assert u.count('E') == v.count('E')
    assert [len(x) for x in slots(u)] == [len(x) for x in slots(v)]
    assert len(slots(u)[0]) <= 1
    if k in {'slide', 'pass'}:
        assert len(u) == 2 and v == u[::-1]
        if k == 'slide':
            assert u[0] in vac
        else:
            assert u[0] in refs and u[1] not in anchors | erase
        return
    if k == 'pack':
        assert (u, v) == (('Z', '.'), ('A', 'D'))
        return
    if k == 'incident':
        assert u[-1] == '.' and v[:2] == u[1::-1]
        assert set(u) & refs and set(u) & {'W', 'A'}
        assert v[2] == ('C+' if u[0] in anchors else 'C-')
        return
    h, = heads(u)
    a = bare(h)
    if k == 'terminal':
        assert u == ('[', 'clean'+e+'@'+a, 'W', 'D') and a in flag
        assert v == ('.', '.', 'A', 'D')
        return
    j, = heads(v)
    b = bare(j)
    if k in {'out', 'sweep'}:
        assert b in plain and u == (b, h) and v == (j, a)
    elif k == 'grow':
        assert u == ('.', '[', h) and v == ('[', j, a) and b == '_'
    elif k == 'in':
        assert a in plain and u == (h, b) and v[0] in plain and v[1:] == (j,)
    elif k == 'shrink':
        assert a in plain and u == ('[', h, b) and v == ('.', '[', j)
    elif k == 'turn':
        assert a == b and u == ('[', h) and v == ('[', j)
    else:
        assert a == b and a in flag and u[0] == h and v[0] == j
        if k in {'empty', 'return', 'finish', 'mode'}:
            assert len(u) == 1
        elif k == 'test':
            assert u[1:] == v[1:] and u[1] == 'W' and u[2] in {'D', 'P+', 'P-'} and len(u) == 3
        else:
            assert k in {'read+', 'read-'} and len(u) == 5
            x, y = (u, v) if k[-1] == '+' else (v, u)
            assert x[1] == y[2] == 'W' and x[2] == y[1] in refs
            assert (x[3], y[3]) in [('.', 'P+'), ('P-', '.')]
            assert x[4] == y[4] and x[4] in {'D', x[3], y[3]} - {'.'}


# L and R are unrestricted exterior. N and H are before and after a
# non-flagged head. V expects W. C, + and - are the three credit phases.
def advance(s, x, scope):
    if s in 'LR':
        yield s, False
    if s == 'L':
        if x == 'Z':
            yield 'R', True
        if x == 'A' or (scope == 'address' and x == 'W'):
            yield ('R' if scope == 'work' else 'C'), True
        if x == '[' and scope != 'address':
            yield 'N', True
    if s == 'V' and x == 'W':
        yield ('R' if scope == 'work' else 'C'), True
    if s in 'NH' and tape(x):
        n = (s == 'H') + ('@' in x)
        if n <= 1 and bare(x) in plain:
            yield 'NH'[n], True
        if n == 1 and bare(x) in flag:
            yield 'V', True
    if s in 'C+-':
        if x == 'D':
            yield 'R', True
        if s == 'C' and x in ('C+', 'C-'):
            yield 'C', True
        if x in ('P+', 'P-') and s in ('C', x[1]):
            yield x[1], True


def overlaps(w, scope):
    visible = parse(w)
    # In a rule the only matter outside the selected projection is on
    # one specified side of its anchor, or the whole rule misses it.
    expected = visible
    if scope == 'address':
        expected = tuple(x for x in visible if x != '[' and not tape(x))
    if scope == 'work':
        expected = tuple(x for x in visible if x not in special-{'['})
    starts = {'both': 'LRNHVC+-', 'address': 'LRC+-', 'work': 'LRNHV'}[scope]
    runs = [(s, s, ()) for s in starts]
    for x in visible:
        runs = [(a, b, part+(x,) if used else part)
                for a, s, part in runs for b, used in advance(s, x, scope)]
    out = set()
    for a, b, part in runs:
        counts[scope] += 1
        assert not part or part == expected, (w, scope, a, b, part)
        marked = next((x for x in part if x in anchors), None)
        k = sum(x in refs for x in w[:w.index(marked)]) if marked else 0
        m = part.count('C+')-part.count('C-')
        p = part.count('P+')-part.count('P-')
        out.add((a, b, bool(marked), bool(part), k-m-p if scope != 'work' else 0))
    return out


def cylinder(k, w):
    # Coordinates in parsed order relative to the head. A read consults
    # one of the two adjacent stream ordinals, independently of placement.
    t = parse(w)
    h, = heads(t)
    at = t.index(h)
    c = {i-at: a for i, a in enumerate(t)}
    if k.startswith('read'):
        r, = set(w) & refs
        c[k] = r
    return h, c


def coverage(group):
    # Each domain below is the full set of distinct positive guards for
    # one headed cell. A missing destination substrate suppresses motion.
    kinds = frozenset(k for k, _, _ in group)
    if kinds in ({'out', 'grow'}, {'turn', 'sweep'}):
        assert {u[-2] for _, u, _ in group} == plain | {'['}
    elif kinds in ({'in'}, {'shrink'}):
        assert {u[-1] for _, u, _ in group} == plain | flag
    elif kinds == {'test'}:
        assert {u[-1] for _, u, _ in group} == {'D', 'P+', 'P-'}
    elif kinds in ({'read+'}, {'read-'}):
        # The nearest ordinal can have any pair. Its placement relative
        # to W and the vacancy is already constrained by form().
        d = next(iter(kinds))[-1]
        push = 'P'+d
        pop = 'P'+('+' if d == '-' else '-')
        choices = {('.', 'D'), ('.', push), (pop, 'D'), (pop, pop)}
        assert {(next(iter(set(u)&refs)),u[-2:]) for _,u,_ in group} == {
            (r,z) for r in refs for z in choices}
        for r in refs:
            assert len({v[0] for _,u,v in group if r in u}) == 1
    else:
        assert len(group) == 1 and next(iter(kinds)) in {
            'finish', 'terminal', 'mode', 'empty', 'return'}


def verify():
    alphabet, exchanges, controls = set(), set(), set()
    commands, domains = defaultdict(list), defaultdict(list)
    assert (base/'onsite.tsv').read_text('ascii').splitlines() == [
        'exchange\tsame-label\tdistinct-copies', 'X\tnon-anchor\tdata',
        'Z\tnon-anchor\tdata', 'Z\tall\teach-classical-bit']
    seen = set()
    for line in (base/'rules.tsv').read_text('ascii').splitlines():
        k, x, y, e = line.split('\t')
        u, v = tuple(x.split()), tuple(y.split())
        assert (u, v) not in seen and (v, u) not in seen
        seen.add((u, v))
        alphabet.update(u+v)
        form(k, u, v, e)
        for scope in ('both', 'work', 'address'):
            assert overlaps(u, scope) == overlaps(v, scope), (scope, line)
        if k in {'pass', 'slide'}:
            exchanges.add(frozenset(u))
        if k not in free:
            controls.update(a.split('@')[0] for a in heads(u+v))
            h, c = cylinder(k, u)
            commands[h].append(c)
            domains[h].append((k,u,v))
        counts['rows'] += 1
        counts['oriented'] += 2
        counts['width'] = max(counts['width'], len(u))
    assert alphabet == anchors | erase | special | plain | flag | {
        q+'@'+a for q in controls for a in plain | flag}
    assert exchanges == {frozenset((a, b)) for a in erase for b in alphabet
                         if a != b and (a in vac or b not in anchors | refs)}
    for h, group in commands.items():
        coverage(domains[h])
        for a, b in combinations(group, 2):
            counts['pairs'] += 1
            assert any(a[i] != b[i] for i in a.keys() & b.keys()), (h, a, b)
    counts.update(symbols=len(alphabet), controls=len(controls), swaps=len(exchanges))
    assert counts['pairs'] == 45876 and counts['swaps'] == 32787
    assert len(seen) == 49906 and len(controls) == 681
    # Non-anchor padding goes only to ordinary vacancies.
    assert len(alphabet)-3 < 8192 and len(alphabet)-3 > 4096
    # Endpoint constants after cancelling rho^d, respectively rho:
    # 2 sqrt(2 alpha)/rho=1, 3/(rho sqrt(q))=3/4,
    # 4/(1-rho)<=5, 2(1-h)/rho <= rho/2.
    r = F(1, 16)
    assert 8*(r*r/8) == r*r and 9/(16/(r*r)) < r*r
    assert 4/(1-r) <= 5 and 5+r/2 < 6
    print(dict(sorted(counts.items())))
    print('PASS cut states and cylinders')


if __name__ == '__main__':
    verify()

