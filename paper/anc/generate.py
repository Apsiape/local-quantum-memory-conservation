"""Section 5, version 1.1.0. Generate the complete logical gate table.
Run with python -I -B generate.py [--check]. No imports from the checkers.
"""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
tracks = 'PQJXYT'
cells = ('_', '0', '1', '#')
flags = ('Fo', 'Fh', 'Fx', 'Fz')
pairs = ('00', '01', '10', '11')
code = {}


def cmd(q, *ins):
    assert q not in code
    code[q] = ins


def transfer(q, branches):
    # Pop P, depositing the scanned symbol on Q before dispatch.
    labels = [q + str(i) + 'save' for i in range(3)]
    cmd(q, 'pop', 'P', 'dead', *labels)
    for label, a, dest in zip(labels, cells[1:], branches, strict=True):
        cmd(label, 'push', 'Q', a, dest)


def interpreter():
    # Prefix pairs 00,01,10 give code symbols, 11 ends the load.
    cmd('load', 'push', 'T', '1', 'bit')
    cmd('bit', 'read', '+', 'lo', 'lo', 'hi', 'hi')
    for i, s in enumerate(('lo', 'hi')):
        cmd(s, 'push', 'T', '1', s+'bit')
        a, b = (('add0', 'add1'), ('mark', 'rewind'))[i]
        cmd(s+'bit', 'read', '+', a, a, b, b)
    for q, x in zip(('add0', 'add1', 'mark'), cells[1:]):
        cmd(q, 'push', 'Q', x, 'load')
    cmd('rewind', 'pop', 'Q', 'seek', 'put0', 'put1', 'put2')
    for i, x in enumerate(cells[1:]):
        cmd('put'+str(i), 'push', 'P', x, 'rewind')

    # Select the record with zero-based index |J|.
    transfer('seek', ('seek', 'seek', 'index'))
    cmd('index', 'pop', 'J', 'tick', 'dead', 'seek', 'dead')
    cmd('tick', 'push', 'T', '1', 'op')
    for s in ('', '0', '1', '00', '01', '10', '11'):
        transfer('op'+s, ('op'+s+'0', 'op'+s+'1', 'dead'))
    for i, s in enumerate(('X', 'Y')):
        for b in '01':
            cmd('op0'+str(i)+b, 'push', s, b, 'target')
        cmd('op10'+str(i), 'pop', s, 'target', 'target', 'skip', 'dead')
    cmd('op110', 'mode', 'input', 'dead', 'dead', 'dead')
    cmd('input', 'read', '+', 'target', 'target', 'skip', 'skip')
    transfer('skip', ('target', 'skip', 'dead'))
    transfer('target', ('rewind', 'more', 'dead'))
    cmd('more', 'push', 'J', '1', 'target')
    cmd('op111', 'mode', 'reset', 'reset', 'outX', 'outZ')
    for axis, e in zip('XZ', ('10', '01')):
        cmd('out'+axis, 'pop', 'X', 'end00', 'end00', 'end'+e, 'dead')

    # Return to the origin, cross T references left, retain the last pair.
    cmd('reset', 'test', 'count', 'back', 'dead')
    cmd('back', 'read', '-', *(['reset']*4))
    cmd('count', 'pop', 'T', 'dead', 'dead', 'sample', 'dead')
    cmd('sample', 'read', '-', *('last'+e for e in pairs))
    for e in pairs:
        cmd('last'+e, 'pop', 'T', 'restore'+e, 'dead', 'sample', 'dead')
        cmd('restore'+e, 'test', 'end'+e, 'dead', 'right'+e)
        cmd('right'+e, 'read', '+', *(['restore'+e]*4))
        cmd('end'+e, 'finish', e)
    cmd('dead', 'stop')


rules = []
states = set()


def head(q, a):
    states.add(q)
    return q+'@'+a


def emit(kind, before, after, e='00'):
    assert len(before) == len(after) and before != after
    rules.append((kind, ' '.join(before), ' '.join(after), e))


def outward(q, a, dest):
    h = head(q, a)
    for b in cells:
        emit('out', [b, h], [head(dest, b), a])
    emit('grow', ['.', '[', h], ['[', head(dest, '_'), a])


def inward(q, a, new, dest):
    for b in cells+flags:
        emit('in', [head(q, a), b], [new, head(dest, b)])


def external(q, f, op, args):
    h = head(q, f)
    if op == 'mode':
        emit('mode', [h], [head(args[flags.index(f)], f)])
    elif op == 'test':
        for z, dst in zip(('D', 'P+', 'P-'), args, strict=True):
            emit('test', [h, 'W', z], [head(dst, f), 'W', z])
    elif op == 'read':
        for e, dst in zip(pairs, args[1:], strict=True):
            r = 'R'+e
            for s in '+-':
                for z in ('D', 'P'+s):
                    x, y = ['W', r], [r, 'W']
                    if s == '-':
                        x, y = y, x
                    x += ['.', z]
                    y += ['P'+s, z]
                    if s != args[0]:
                        x, y = y, x
                    emit('read'+args[0], [h]+x, [head(dst, f)]+y)
    else:
        assert op == 'finish'
        emit('finish', [h], [head('sweep'+args[0], f)])


def stack(q, op, args):
    j = tracks.index(args[0])+1
    n = len(tracks)
    # .oK means K steps still to go. .o0 examines this column.
    for f in flags:
        outward(q, f, q+'.o'+str(j-1))
    for a in cells:
        for k in range(1, n):
            outward(q+'.o'+str(k), a, q+'.o'+str(k-1))
        if a != '_':
            outward(q+'.o0', a, q+'.o'+str(n-1))
        elif op == 'push':
            inward(q+'.o0', a, args[1], 'ret.'+args[2])
        else:
            inward(q+'.o0', a, a, q+'.i'+str(n-1))
    if op == 'pop':
        for k in range(n):
            u = q+'.i'+str(k)
            for f in flags:
                emit('empty', [head(u, f)], [head(args[1], f)])
            if k:
                for a in cells:
                    inward(u, a, a, q+'.i'+str(k-1))
            else:
                for a, dest in zip(cells[1:], args[2:], strict=True):
                    inward(u, a, '_', 'ret.'+dest)


def lower():
    for q, (op, *args) in code.items():
        if op in ('push', 'pop'):
            stack(q, op, args)
        elif op != 'stop':
            for f in flags:
                external(q, f, op, args)
    for q in sorted(states):
        if q.startswith('ret.'):
            for a in cells:
                inward(q, a, a, q)
            for f in flags:
                emit('return', [head(q, f)], [head(q[4:], f)])
    for e in pairs:
        s, c = 'sweep'+e, 'clean'+e
        for a in cells+flags:
            h = head(s, a)
            for b in cells:
                emit('sweep', [b, h], [head(s, b), a])
            emit('turn', ['[', h], ['[', head(c, a)])
            if a in flags:
                emit('terminal', ['[', head(c, a), 'W', 'D'], ['.', '.', 'A', 'D'], e)
            else:
                for b in cells+flags:
                    emit('shrink', ['[', head(c, a), b], ['.', '[', head(c, b)])


def layout():
    refs = ['R'+e for e in pairs]
    anchors = ['A', 'W', 'Z']
    emit('pack', ['Z', '.'], ['A', 'D'])
    for a in anchors[:2]:
        for r in refs:
            emit('incident', [a, r, '.'], [r, a, 'C+'])
            emit('incident', [r, a, '.'], [a, r, 'C-'])
    fixed = ['[', 'D', 'C+', 'C-', 'P+', 'P-', *cells, *flags]
    fixed += [q+'@'+a for q in sorted(states) for a in cells+flags]
    for v in ['.', 'E']:
        for a in anchors+refs+fixed+(['E'] if v == '.' else []):
            emit('slide', [v, a], [a, v])
    for r in refs:
        for a in fixed:
            emit('pass', [r, a], [a, r])


def save(name, rows):
    data = ''.join('\t'.join(r)+'\n' for r in rows).encode('ascii')
    p = ROOT / name
    if sys.argv[1:] == ['--check']:
        if p.read_bytes() != data:
            raise ValueError(name+' differs')
    else:
        assert len(sys.argv) == 1
        p.write_bytes(data)
    print(name, len(rows))


if __name__ == '__main__':
    interpreter()
    lower()
    layout()
    save('machine.tsv', [(q, *args) for q, args in code.items()])
    save('rules.tsv', rules)
    save('onsite.tsv', [('exchange', 'same-label', 'distinct-copies'),
                        ('X', 'non-anchor', 'data'),
                        ('Z', 'non-anchor', 'data'),
                        ('Z', 'all', 'each-classical-bit')])
    print('states', len(states), 'logical symbols', 23+8*len(states))

