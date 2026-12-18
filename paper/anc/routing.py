"""End-to-end stress on the ordered reference interface.
Run python -I -B routing.py. No universal program is simulated.
For each of 5^10 small neighbourhoods, carry out two finite excursions on
physical strings. Check against an independent read-only indexed stream
and relative order calculation (including each intervening anchor).
"""
from collections import Counter
from itertools import product
import json
from pathlib import Path
from time import monotonic

# A = open foreign anchor, Z = packed one, @ = pivot, R = reference,
# . = hole. q and | are
# the flagged work head and bracket.  The other tokens are opaque.  D is
# the actual delimiter, + and - are incidental credits, > and < programmed.
CATEGORIES = "AZ.RX"
JUNK = "d+-><|wt"
LENGTH = 5


def word_for(left,right):
    # Rotate the identities of irrelevant letters.  Every site in a flank
    # can be empty, open or packed station, reference or opaque cargo.
    t = LENGTH+1
    u = left+right
    idx = u.count("R")
    u = "".join(JUNK[(i+idx)%len(JUNK)] if s=="X" else s for i,s in enumerate(u))
    # t passages per station, one unpacking each, t programmed credits.
    reserve = 2*LENGTH*(t+1)+t
    return "R"*t + u[:LENGTH] + "|q@D" + u[LENGTH:] + "R"*t + "."*reserve


def order_model(initial,t):
    """Engine I. No physical swaps. Ordinals in the initial stream.
    Count exact numbers of incidental passages separately for every
    foreign station, by the number of requested letters beyond it."""
    cut = initial.index("@")
    bits = [i for i,x in enumerate(initial) if x=="R"]
    k = sum(i<cut for i in bits)
    right = bits[k:k+t]
    left = bits[k-t:k][::-1]
    assert len(left)==len(right)==t
    nleft, nright = [], []
    for i,x in enumerate(initial):
        if x in "AZ":
            if i < cut:
                nleft.append(sum(p<i for p in left))
            else:
                nright.append(sum(p>i for p in right))
    return right+left, nleft, nright


def physical(initial,t):
    """Engine S. Execute and undo actual bounded substitutions. Labels
    are original physical positions, so even equal bit values are distinct.
    Absolute positions can change throughout the excursion."""
    board = list(initial)
    ids = list(range(len(board)))
    # Tag each foreign station independently with its rank on its side.
    cut = initial.index("@")
    a1 = [i for i in range(cut) if board[i] in "AZ"]
    a2 = [i for i in range(cut+1,len(board)) if board[i] in "AZ"]
    through1,through2 = [0]*len(a1),[0]*len(a2)
    log = []
    reads = []
    count = 0

    def swap(i):
        nonlocal count
        a,b = board[i:i+2]
        assert (a!=b and ("." in (a,b) or
                ("R" in (a,b) and a not in "A@" and b not in "A@")))
        log.append((i,2))
        board[i],board[i+1] = b,a
        ids[i],ids[i+1] = ids[i+1],ids[i]
        count += 1

    def give_hole(i):
        # Bubble the nearest vacancy from the right. This can move the pivot.
        q = board.index(".",i)
        for k in range(q-1,i-1,-1):
            swap(k)

    def incident(i):
        nonlocal count
        give_hole(i+2)
        old = "".join(board[i:i+3])
        if old=="AR.":
            through2[a2.index(ids[i])] += 1
            board[i:i+3] = "RA+"
        elif old=="RA.":
            through1[a1.index(ids[i+1])] += 1
            board[i:i+3] = "AR-"
        else:
            raise AssertionError((old,initial))
        ids[i],ids[i+1] = ids[i+1],ids[i]
        log.append((i,3))
        count += 1

    def undo(depth):
        nonlocal count
        while len(log)>depth:
            i,width = log.pop()
            if width==1:
                assert board[i:i+2] == ["A","d"]
                board[i:i+2] = "Z."
                count += 1
                continue
            if width==5:
                h = "".join(board[i:i+5])
                if h[:4]=="qR@>":
                    assert h[4] in ">D"
                    board[i:i+4]="q@R."
                else:
                    assert h[:4]=="q@R<" and h[4] in "<D"
                    board[i:i+4]="qR@."
                i += 1
            elif width==3:
                h = "".join(board[i:i+3])
                if h=="RA+":
                    board[i:i+3]="AR."
                else:
                    assert h=="AR-"
                    board[i:i+3]="RA."
            else:
                board[i], board[i+1] = board[i+1], board[i]
            ids[i],ids[i+1]=ids[i+1],ids[i]
            count += 1

    # Unpack every neighbouring station. Its auxiliary delimiter d is
    # a plain non-anchor token for passage. Undo to exactly the packed form.
    while "Z" in board:
        j = board.index("Z")
        give_hole(j+1)
        assert board[j:j+2] == ["Z","."]
        board[j:j+2] = "Ad"
        log.append((j,1))
        count += 1
    # Gather incoming letters in order. The right block starts just
    # after D. The left ends just before the live bracket.
    for k in range(t):
        start = board.index("D")+1+k
        p = board.index("R",start)
        while p>start:
            if board[p-1]=="A":
                incident(p-1)
            else:
                swap(p-1)
            p -= 1
    for k in range(t):
        h = board.index("q")-1
        p = len(board)-1-board[::-1].index("R",len(board)-(h-k))
        while p<board.index("q")-2-k:
            if board[p+1]=="A":
                incident(p)
            else:
                swap(p)
            p += 1
    depth = len(log)
    bank = board.copy()
    assert "R"*t+"|q@D"+"R"*t in "".join(board)

    # The t moves right. The exact inverse supplied by the program
    # returns to the origin. Then t moves left and back.
    for side in (1,-1):
        for k in range(t):
            q = board.index("q")
            if side==1:
                p = board.index("D")+1
                assert board[p]=="R"
                for j in range(p-1,q+1,-1):
                    swap(j)
            else:
                assert board[q-2]=="R"
                swap(q-2)
                swap(q-1)
                q -= 1
            give_hole(q+3)
            h = "".join(board[q:q+5])
            if side==1:
                assert h[:4]=="q@R." and h[4] in ">D"
                reads.append(ids[q+2])
                board[q:q+4]="qR@>"
            else:
                assert h[:4]=="qR@." and h[4] in "<D"
                reads.append(ids[q+1])
                board[q:q+4]="q@R<"
            ids[q+1],ids[q+2] = ids[q+2],ids[q+1]
            log.append((q,5))
            count += 1
            if side==1:
                swap(q)
                swap(q-1)
            else:
                for j in range(q+2,board.index("D")):
                    swap(j)
        undo(depth)
        assert board == bank
    undo(0)
    assert "".join(board)==initial and ids==list(range(len(ids)))
    # At the flagged terminal the q state encodes the sign just read.
    # Erase bracket and cell, then pack the pivot (mode abstracted here).
    j = board.index("@")
    assert board[j-2:j+2] == list("|q@D")
    board[j-2:j+2] = list("..@D")
    board[j:j+2] = list("Z.")
    assert "".join(board)==initial.replace("|q@D","..Z.")
    return (reads,through1,through2),count+2


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = {"engines":["ordered initial cuts and labelled incidence counts",
                     "literal local moves with a reversible history"],
           "scope":"Exhaustive on five mobility types in each of ten positions. Finite excursions, not general programs.",
           "directions":"six reads right and back, six left and back",
           "width":LENGTH,"alphabet":CATEGORIES,"batches":[]}
    # First check the all-packed environment at the maximal budget.
    hard = word_for("Z"*LENGTH,"Z"*LENGTH)
    assert physical(hard,LENGTH+1)[0] == order_model(hard,LENGTH+1)
    out["all_packed_regression"] = True
    start = monotonic()
    total = 0
    edges = 0
    histogram = Counter()
    for left in product(CATEGORIES,repeat=LENGTH):
        l = "".join(left)
        for right in product(CATEGORIES,repeat=LENGTH):
            w = word_for(l,"".join(right))
            ideal = order_model(w,LENGTH+1)
            result,moves = physical(w,LENGTH+1)
            assert result == ideal,(w,ideal,result)
            total += 1
            edges += moves
            histogram[sum(ideal[1])+sum(ideal[2])] += 1
        if total==3125 or total % 156250==0 or total==len(CATEGORIES)**(2*LENGTH):
            elapsed = round(monotonic()-start,2)
            print(total,edges,elapsed,flush=True)
            out["batches"].append([total,edges,elapsed])
            out["all_cases_complete"] = total == len(CATEGORIES)**(2*LENGTH)
            out["contexts_by_total_import_crossings"] = dict(sorted(histogram.items()))
            Path("routing.run.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
    assert total == len(CATEGORIES)**(2*LENGTH)


if __name__ == "__main__":
    main()
