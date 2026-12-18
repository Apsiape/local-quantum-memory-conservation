"""Concrete path witnesses for all three entry formats, using only rules.tsv.
An ordinary vacancy bank at the far right abbreviates consecutive checked
slides. Reference and anchor identities are assigned by ordinal.
"""
from collections import Counter, defaultdict
from pathlib import Path

if not __debug__:
    raise RuntimeError('enable assertions')
file = Path(__file__).with_name('rules.tsv')
moves = defaultdict(list)
edges = set()
stats = Counter()
for row in file.read_text('ascii').splitlines():
    kind, x, y, e = row.split('\t')
    u, v = x.split(), y.split()
    edges.add((tuple(u), tuple(v)))
    edges.add((tuple(v), tuple(u)))
    if kind not in ('pack', 'slide', 'pass', 'incident'):
        a, = [z for z in u if '@' in z]
        moves[a].append((kind, u, v, e))
alphabet = {x for u, v in edges for x in u+v}
for a in alphabet-{'.'}:
    assert (('.', a), (a, '.')) in edges


def code(rows):
    return ''.join('#'+format(op, '03b')+'1'*i+'0'+'1'*j+'0' for op, i, j in rows)


def reference_run(rows, stream):
    # Direct interpreter without tape, scanning, holes or addresses.
    stacks = [[], []]
    pc = t = n = 0
    while t < 100:
        op, a, b = rows[pc]
        t += 1
        if op == 7:
            return t, n, stacks[0][::-1]
        if op < 4:
            stacks[op//2].append(op % 2)
            pc = a
        elif op < 6:
            st = stacks[op-4]
            pc = b if st and st.pop() else a
        else:
            pc = b if stream[n] == '1' else a
            n += 1
    raise AssertionError('nonterminating test')


def witness(rows, mode, stream='', salt=0):
    text = code(rows)
    t, n, output = reference_run(rows, stream)
    if mode == 'Fo':
        data = ''.join({'0':'00','1':'01','#':'10'}[x] for x in text)+'11'+stream[:n]
        t += len(data)-n
        tape = ['load@Fo']
    else:
        assert not n
        data = ''
        tape = [a for c in text for a in ['_']*5+[c]]+['seek@'+mode]
    left = ['R'+format((i+salt)%4, '02b') for i in range(t)][::-1]
    right = ['R'+c+str(i%2) for i, c in enumerate(data)]
    if mode in ('Fo', 'Fh'):
        frame = left[0][1:]
    else:
        frame = ('10' if mode == 'Fx' else '01') if output and output[0] else '00'
    # Stray head, mixed credits, reserves, packed, open and working stations.
    junk = ['Z', 'A', 'P-', 'P+', 'load@0', 'W', 'C-', 'E', 'D']
    outer_l, outer_r = left+junk, junk[::-1]+right
    w = outer_l+['[']+tape+['W', 'D']+outer_r
    target = outer_l+['Z']+outer_r
    size = len(w)+800
    slots = lambda z: sum(1 if a in ('A','W','Z') else 2 for a in z)
    original_B = slots(w)+2*(size-len(w))
    undo = []
    cut = len(left)
    passed = []
    max_used = len(w)

    def apply(i, u, v):
        nonlocal max_used
        assert (tuple(u), tuple(v)) in edges, (u, v)
        # Slide each required hole in from the right, then slide any
        # released holes back. The non-hole list determines every index.
        old = [a for a in u if a != '.']
        new = [a for a in v if a != '.']
        assert w[i:i+len(old)] == old and size-len(w) >= u.count('.')
        assert slots(u) == slots(v)
        w[i:i+len(old)] = new
        max_used = max(max_used, len(w))
        stats['blocks'] += 1

    def swap(i):
        u = w[i:i+2]
        apply(i, u, u[::-1])

    def gather(i, before, after, side):
        apply(i, before, after)
        pos = i if side == 1 else len(w)-i
        undo.append((side, pos, after, before))

    # Gather nearest first. The log measures offsets from the exterior
    # end on that side, so changing the middle word cannot invalidate it.
    for side, block in [(1, left), (-1, right)]:
        for rank in range(len(block)):
            if side == 1:
                i = len(left)-rank-1
            else:
                i = len(w)-len(right)+rank
            r = w[i]
            assert r.startswith('R')
            while True:
                j = i+side
                if side == 1 and j == w.index('[')-rank:
                    break
                if side == -1 and j == w.index('D', w.index('['))+rank:
                    break
                a = w[j]
                if a == 'Z':
                    gather(j, ['Z','.'], ['A','D'], side)
                    if side == -1:
                        i += 1
                    continue
                k = min(i,j)
                pair = w[k:k+2]
                assert pair[0 if side == 1 else 1] == r
                if a in ('A','W'):
                    sign = 'C-' if side == 1 else 'C+'
                    gather(k, pair+['.'], pair[::-1]+[sign], side)
                else:
                    gather(k, pair, pair[::-1], side)
                i += side
    start = w.index('[')
    assert w[start-len(left):start] == left
    stop = start+len(tape)+3
    assert w[stop:stop+len(right)] == right
    pos = start+len(tape)
    for step in range(2000000):
        h = w[pos]
        group = moves[h]
        assert group, (h, w[pos-1:pos+4])
        external = group[0][0].startswith('read')
        if external:
            direction = 1 if group[0][0]=='read+' else -1
            if direction > 0:
                end = w.index('D', pos)
                for i in range(end, pos+1, -1):
                    swap(i)
                r = w[pos+2]
            else:
                begin = w.index('[')
                for i in range(begin-1, pos):
                    swap(i)
                pos -= 1
                r = w[pos+1]
            idx = cut-int(direction < 0)
            assert r == (left+right)[idx] and 0 <= idx < len(left+right)
            passed.append((direction, idx))
            cut += direction
        options = []
        for k, u, v, e in group:
            x = [a for a in u if a != '.']
            i = pos-x.index(h)
            if w[i:i+len(x)] == x:
                options.append((i, k, u, v, e))
        assert len(options)==1, (h,w[pos-2:pos+6],options)
        i, k, u, v, e = options[0]
        if h == 'op111@'+mode:
            # Tape tracks run away from the flag, P,Q,J,X,Y,T in order.
            entries = w[w.index('[')+1:pos][::-1]
            assert [int(a) for a in entries[3::6][::-1] if a!='_'] == output
            assert entries[5::6].count('1') == t
        apply(i, u, v)
        if k == 'terminal':
            assert e == frame and cut == len(left)
            apply(i, ['A','D'], ['Z','.'])
            break
        pos = i+next(j for j,a in enumerate(x for x in v if x!='.') if '@' in a)
        if external:
            if direction > 0:
                for j in range(pos, w.index('[')-1, -1):
                    swap(j)
                pos += 1
            else:
                for j in range(pos+2, w.index('D', pos)):
                    swap(j)
    else:
        raise AssertionError('step limit')
    k0 = len(left)
    far = k0+len(right)
    want = [(1,i) for i in range(k0,far)]+[(-1,i) for i in reversed(range(k0,far))]
    if mode in ('Fo','Fh'):
        want += [(-1,i) for i in reversed(range(t))]+[(1,i) for i in range(t)]
    assert passed == want
    for side, off, u, v in reversed(undo):
        apply(off if side==1 else len(w)-off, u, v)
    assert w == target and slots(w)+2*(size-len(w)) == original_B
    stats['paths'] += 1
    stats['reads'] += len(passed)
    stats['peak_sites'] = max(max_used, stats['peak_sites'])


if __name__ == '__main__':
    halt = (7,0,0)
    for s in range(4):
        witness([halt], 'Fo', salt=s)
    for bit in '01':
        witness([(6,1,2),halt,(1,1,1)], 'Fo', bit+'101')
    # Two pops choose different targets. A backwards jump revisits a
    # record with an empty stack. Exercise all eight opcodes.
    multi = [(0,1,0),(1,2,0),(4,6,3),(3,4,0),(5,5,2),(2,6,0),halt]
    for s in range(4):
        witness(multi, 'Fh', salt=s)
    for flag in ('Fx','Fz'):
        for bit in (0,1):
            witness([(bit,1,0),halt], flag)
    print(dict(stats))
    print('PASS literal paths')

