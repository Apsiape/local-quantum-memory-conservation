"""Executable microscopic expansion of the two logical tables.
Iterators use constant space per site. A gate record contains the two
blocks and the forward data permutation (source index for each destination).
Apply Z^e1 X^e2 to the transported anchor and the adjoint on the reverse.
Singleton tests specify a projector on labels or a bit index.
"""
from pathlib import Path
from math import prod

base = Path(__file__).resolve().parent
rows = [line.split('\t') for line in (base/'rules.tsv').read_text('ascii').splitlines()]
onsite = [line.split('\t') for line in (base/'onsite.tsv').read_text('ascii').splitlines()]
alphabet = sorted({a for _, x, y, _ in rows for a in (x+' '+y).split()})
anchors = {'A', 'W', 'Z'}


def digits(radices):
    for n in range(prod(radices)):
        v = []
        for r in reversed(radices):
            n, d = divmod(n, r)
            v.append(d)
        yield tuple(reversed(v))


class Lift:
    def __init__(self, ell):
        assert ell >= 4
        self.a = 1 << (2*ell+3)
        self.q = 2*self.a
        self.size = 2*self.a**3*self.q**2

    def copies(self, s, colour, B):
        a, q = self.a, self.q
        if s in anchors:
            mode = 2*(a-1) if s == 'Z' else 1
            return (a-1)*mode*(1+q*(a-1)*(colour == B[0]))
        weight = 8192-(len(alphabet)-4) if s == '.' else 1
        return weight*(2*a*a//8192)

    def assign(self, w, labels):
        it = iter(labels)
        return [(s, next(it), (next(it),)) if s in anchors else
                (s, None, (next(it), next(it))) for s in w]

    def block(self, w, colours, letters):
        c, b = iter(colours), iter(letters)
        return [(s, next(c), (next(b),)) if s in anchors else
                (s, None, (next(b), next(b))) for s in w]

    def expand(self, row):
        _, old, new, e = row
        u, v = old.split(), new.split()
        locations = lambda w: sorted(range(len(w)), key=lambda i: w[i] not in anchors)
        src, dst = locations(u), locations(v)
        perm = tuple(src[dst.index(i)] for i in range(len(v)))
        k = sum(s in anchors for s in u)
        assert k == sum(s in anchors for s in v) <= 1
        for labels in digits([self.q]*(2*len(u))):
            x, y = (self.block(w, labels[:k], labels[k:]) for w in (u,v))
            for ids in digits([self.copies(*s) for s in x+y]):
                z = [(*s,j) for s,j in zip(x+y, ids)]
                yield ('exchange', z[:len(u)], z[len(u):], perm, e)

    def tests(self):
        for op, guard, target in onsite:
            if op == 'exchange':
                for s in alphabet:
                    for labels in digits([self.q,self.q]):
                        x, = self.assign([s],labels)
                        for i in range(self.copies(*x)):
                            for j in range(i):
                                yield ('exchange', [(*x,j)], [(*x,i)], (0,), '00')
            elif target == 'data':
                yield (op,guard,target)
            else:
                for bit in range(self.size.bit_length()-1):
                    yield (op,target,bit)


def check():
    assert onsite == [['exchange','same-label','distinct-copies'],
                      ['X','non-anchor','data'], ['Z','non-anchor','data'],
                      ['Z','all','each-classical-bit']]
    assert len(alphabet) == 5471
    for ell in range(4,12):
        rule = Lift(ell)
        q, size = rule.q, rule.size
        mass = sum(rule.copies(s,None,(0,0))*q*q for s in alphabet if s not in anchors)
        assert mass * rule.a == size
        for s in anchors:
            mass += q*(rule.copies(s, 0, (0,))+(q-1)*rule.copies(s, 0, (1,)))
        assert mass == size == 1 << (size.bit_length()-1)
    for row in rows:
        _,x,y,perm,e = next(rule.expand(row))
        assert sorted(perm) == list(range(len(x)))
        for i,j in enumerate(perm):
            assert (x[j][0] in anchors) == (y[i][0] in anchors)
        assert x != y
    print('PASS microscopic multiplicities, tests and data permutations')


if __name__ == '__main__':
    check()

