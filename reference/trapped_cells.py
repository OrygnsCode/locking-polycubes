# counts free polycubes with n cells that can be trapped by a copy of themselves, for small n.
#
# hold P still and put a copy Q = M(P) + v next to it (M one of the 24 rotations, identity
# included, v an integer vector) so they don't overlap. then move Q by translations only, one
# step along an axis at a time, never overlapping P.
#   Q is trapped  if no sequence of steps gets it away from P,
#   Q is immobile if it can't take even one step.
# P counts if some rotation and some v give a trapped (or immobile) copy. polycubes are counted
# up to rotation and reflection (free polycubes, A038119).
#
#   python trapped_cells.py [nmax] [reflect]
#
# prints n, A038119(n), how many are trapped, how many immobile. with "reflect" the copy can be
# any of the 48 symmetries instead of the 24 rotations. default nmax = 7.
#
# it works straight from the cells: overlap is two bit masks ANDed, for every position of the
# copy near P, and a flood fill from far away finds what can escape. any free position the flood
# doesn't reach is trapped. it's slow: n = 7 takes a few seconds, n = 8 about a minute
# (twice that with "reflect"), and each n after that about ten times longer.
import sys
from itertools import permutations, product

UNITS = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
SIDE = 32                                   # cells live in a 32 x 32 x 32 box; enough for n <= 9


def signed_permutations():
    # all 48 symmetries of the cube as (perm, signs, determinant)
    out = []
    for perm in permutations(range(3)):
        inversions = sum(perm[i] > perm[j] for i in range(3) for j in range(i + 1, 3))
        for signs in product((1, -1), repeat=3):
            out.append((perm, signs, (-1) ** inversions * signs[0] * signs[1] * signs[2]))
    return out


ALL48 = signed_permutations()
ROTATIONS = [m for m in ALL48 if m[2] == 1]


def image(m, cell):
    perm, signs, _ = m
    return tuple(signs[i] * cell[perm[i]] for i in range(3))


def canonical(cells):
    # smallest translated image under the 48 symmetries, so one name per free polycube
    best = None
    for m in ALL48:
        img = [image(m, c) for c in cells]
        low = [min(c[i] for c in img) for i in range(3)]
        key = tuple(sorted(tuple(c[i] - low[i] for i in range(3)) for c in img))
        if best is None or key < best:
            best = key
    return best


def grow(level):
    # all free polycubes with one more cell
    bigger = set()
    for shape in level:
        cells = set(shape)
        for c in shape:
            for u in UNITS:
                d = (c[0] + u[0], c[1] + u[1], c[2] + u[2])
                if d not in cells:
                    bigger.add(canonical(list(cells) + [d]))
    return bigger


def mask(cells):
    m = 0
    for x, y, z in cells:
        m |= 1 << (x + SIDE * (y + SIDE * z))
    return m


def trapped_and_immobile(shape, matrices):
    n = len(shape)
    assert 3 * n + 3 < SIDE
    P = [(x + n + 1, y + n + 1, z + n + 1) for x, y, z in shape]          # room for the copy on every side
    p_mask = mask(P)
    p_low = [min(c[i] for c in P) for i in range(3)]
    p_high = [max(c[i] for c in P) for i in range(3)]
    trapped = immobile = False
    for m in matrices:
        turned = [image(m, c) for c in shape]
        low = [min(c[i] for c in turned) for i in range(3)]
        Q = [tuple(c[i] - low[i] for i in range(3)) for c in turned]       # the copy, pushed into the corner
        q_high = [max(c[i] for c in Q) for i in range(3)]
        q_mask = mask(Q)
        # every position where the copy's box meets P's box, plus one layer around that. in the
        # outer layer the boxes are apart along some axis, so the copy can just slide off that
        # way, which is why the outer layer counts as far away.
        first = [p_low[i] - q_high[i] - 1 for i in range(3)]
        last = [p_high[i] + 1 for i in range(3)]
        free = {}
        for t in product(*[range(first[i], last[i] + 1) for i in range(3)]):
            shifted = q_mask << (t[0] + SIDE * (t[1] + SIDE * t[2]))
            free[t] = (p_mask & shifted) == 0
        start = tuple(first)
        reached = {start}
        stack = [start]
        while stack:                                                        # flood fill from far away
            t = stack.pop()
            for u in UNITS:
                s = (t[0] + u[0], t[1] + u[1], t[2] + u[2])
                if free.get(s) and s not in reached:
                    reached.add(s)
                    stack.append(s)
        for t, is_free in free.items():
            if is_free and t not in reached:
                trapped = True
                if not any(free[(t[0] + u[0], t[1] + u[1], t[2] + u[2])] for u in UNITS):
                    immobile = True
        if immobile:
            break
    return trapped, immobile


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    matrices = ALL48 if "reflect" in sys.argv[2:] else ROTATIONS
    level = {canonical([(0, 0, 0)])}
    for n in range(1, nmax + 1):
        if n > 1:
            level = grow(level)
        results = [trapped_and_immobile(s, matrices) for s in level]
        print(n, len(level), sum(t for t, _ in results), sum(i for _, i in results), flush=True)


if __name__ == "__main__":
    main()
