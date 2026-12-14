"""The finite facts used in the proof of Theorem 5.1 (more than 2^206 isomorphism classes).

  (a) the fiber images w_p (rows modulo vectors constant on fibers, over F_2) are 217 distinct vectors,
      and they do not depend on z;
  (b) the 651 pair sums r_{p,h} + r_{p,h'} are distinct and nonzero, and do not depend on z;
  (c) exactly 217 sets D of four sites have w-sum zero; each is a coclique of Q, and exactly 120 sites
      q (all outside D) have an odd number of neighbors in D;
  (d) each coordinate at each site is used by exactly 50 contacts;
  (e) the parity vectors of the support components take two values, one on U and one off U;
  (f) random members have only the 217 fibers as zero-sum 4-sets;
  (g) the final inequality;
  (h) the factor 4 of Step 3 is attained (relabeling on U).
"""
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import matrices, contacts, lift  # noqa: E402
from structure import components, zero_sum_quads  # noqa: E402

U = set(range(31, 124))


def bits(row):
    return int(''.join(map(str, row)), 2)


def images(A):
    """w_p: row of the first vertex of fiber p, with each fiber block reduced so its first entry is 0."""
    W = []
    for p in range(217):
        r = A[4 * p].copy()
        for q in range(217):
            if r[4 * q]:
                r[4 * q:4 * q + 4] ^= 1
        W.append(bits(r))
    return W


def main():
    rng = np.random.default_rng(206)
    _, Q, S = matrices('A')
    zs = [set(), set(range(31))] + [set(np.nonzero(rng.integers(0, 2, 217))[0].tolist()) for _ in range(2)]
    Ws, Ps = [], []
    for z in zs:
        A = lift(contacts('A', z))
        W = images(A)
        R = [bits(r) for r in A]
        for p in range(217):          # the four rows of a fiber sum to zero over F_2
            assert R[4 * p] ^ R[4 * p + 1] ^ R[4 * p + 2] ^ R[4 * p + 3] == 0
        pairs = [R[4 * p] ^ R[4 * p + t] for p in range(217) for t in (1, 2, 3)]
        Ws.append(W)
        Ps.append(pairs)
    assert len(set(Ws[0])) == 217 and all(W == Ws[0] for W in Ws)
    assert len(set(Ps[0])) == 651 and 0 not in Ps[0] and all(P == Ps[0] for P in Ps)
    print('(a) 217 distinct fiber images, (b) 651 distinct nonzero pair sums; both unchanged by switching')
    W = Ws[0]
    by = defaultdict(list)
    for i, j in combinations(range(217), 2):
        by[W[i] ^ W[j]].append((i, j))
    Ds = set()
    for L in by.values():
        for (i, j), (k, l) in combinations(L, 2):
            if len({i, j, k, l}) == 4:
                Ds.add(tuple(sorted((i, j, k, l))))
    assert len(Ds) == 217
    for D in Ds:
        assert Q[np.ix_(D, D)].sum() == 0
        odd = {q for q in range(217) if Q[list(D), q].sum() % 2}
        assert len(odd) == 120 and not odd & set(D)
    print('(c) exactly 217 four-site sets with zero image sum; all are cocliques of Q with 120 odd sites outside')
    use = Counter()
    for (p, q), (a, b, e) in contacts('A').items():
        use[(p, a)] += 1
    assert set(use.values()) == {50} and len(use) == 651
    print('(d) every coordinate at every site is used by exactly 50 contacts')
    comps = sorted(components(S), key=len)
    lab = {u: k for k, c in enumerate(comps) for u in c}
    par = {p: tuple(Counter(lab[3 * p + a] for a in range(3))[k] % 2 for k in range(3)) for p in range(217)}
    vals = Counter(par.values())
    assert len(vals) == 2 and {par[p] for p in U} == {(1, 1, 1)} and len({par[p] for p in range(217) if p not in U}) == 1
    print('(e) parity vectors (components ordered 93, 279, 279):', dict(vals))
    for z in zs[2:]:
        A = lift(contacts('A', z))
        assert len(zero_sum_quads(A)) == 217
    print('(f) two random members: the 217 fibers are the only zero-sum 4-sets')
    # the factor 4 of Step 3 is attained: relabeling h -> (-h1,-h2,h3) on U maps A_{z+1_U} onto A_z
    from rebuild import H
    Hl = list(H)
    P = np.array([4 * (v // 4) + Hl.index((-Hl[v % 4][0], -Hl[v % 4][1], Hl[v % 4][2])) if 31 <= v // 4 < 124 else v
                  for v in range(868)])
    for z in zs[:3]:
        A1 = lift(contacts('A', z))
        A2 = lift(contacts('A', z ^ U))
        assert (A2[np.ix_(P, P)] == A1).all()
    print('(h) relabeling h -> (-h1,-h2,h3) on U maps A_{z+1_U} onto A_z (three strings z)')
    bad = 217 * 4 ** 4 * 2 ** (217 - 120)
    assert 2 ** 217 - bad > 2 ** 206 * 465 * 4
    import math
    print(f'(g) (2^217 - 217*4^4*2^97)/(465*4) = 2^{math.log2((2**217 - bad) / 1860):.4f} > 2^206')
    print('count OK')


if __name__ == '__main__':
    main()
