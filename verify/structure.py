"""Section 4: computed properties of the two examples.

  * components of the support of S, their descriptions, 50-regularity and spectra (Proposition 3.3);
  * |Aut Q| = 930, setwise stabilizer of U = sites 31..123 of order 465 (fact (f) of Section 5);
  * |Aut A| = 2790, |Aut B| = 930, orbits, fiber-preserving subgroups of order 930 with kernel {1, t},
    inducing G on the sites;
  * zero-sum 4-sets of rows over F_2 and all lift structures (Proposition 4.1), Aut A transitive on them;
  * B is isomorphic to A switched on layer 0, and not to A (Remark 3.2);
  * 2-ranks, K4 counts (Table 2); the involution t (Remark 4.2, on A, B and pseudo-random members, seed 4);
  * the 31 Delsarte 7-cliques of Kovaľ's graph give 31 disjoint Hoffman 28-cocliques (Remark 4.4; checked on A
    and B, and true in every lift because fibers are cocliques and Q-non-adjacent sites carry no edges).
Needs numpy and python-igraph (bliss).
"""
import sys
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import numpy as np
import igraph as ig

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import matrices, contacts, lift  # noqa: E402
from g6io import g6  # noqa: E402

GRAPHS = HERE.parent / 'graphs'
U = set(range(31, 124))


def G(M):
    return ig.Graph.Adjacency((np.asarray(M) > 0).tolist(), mode='undirected')


def orbits(n, gens):
    par = list(range(n))

    def f(u):
        while par[u] != u:
            par[u] = par[par[u]]
            u = par[u]
        return u
    for p in gens:
        for i, j in enumerate(p):
            a, b = f(i), f(j)
            if a != b:
                par[a] = b
    return sorted(Counter(f(i) for i in range(n)).values())


def components(S):
    n = len(S)
    lab = -np.ones(n, dtype=int)
    out = []
    for s in range(n):
        if lab[s] >= 0:
            continue
        lab[s] = len(out)
        st, comp = [s], []
        while st:
            u = st.pop()
            comp.append(u)
            for w in np.nonzero(S[u])[0]:
                if lab[w] < 0:
                    lab[w] = len(out)
                    st.append(w)
        out.append(sorted(comp))
    return out


def rank2(M):
    M = (np.asarray(M) % 2).astype(np.uint8)
    r = 0
    for c in range(M.shape[1]):
        piv = next((i for i in range(r, M.shape[0]) if M[i, c]), None)
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        nz = np.nonzero(M[:, c])[0]
        M[nz[nz != r]] ^= M[r]
        r += 1
    return r


def zero_sum_quads(A):
    R = [int(''.join(map(str, r)), 2) for r in A]
    by = defaultdict(list)
    for i, j in combinations(range(len(A)), 2):
        by[R[i] ^ R[j]].append((i, j))
    quads = set()
    for L in by.values():
        for (i, j), (k, l) in combinations(L, 2):
            s = frozenset((i, j, k, l))
            if len(s) == 4:
                quads.add(tuple(sorted(s)))
    return sorted(quads)


def lift_structures(A, quads):
    """All partitions of V into zero-sum 4-sets with 0 or a 2-regular bipartite graph between any two parts."""
    nq = len(quads)
    Qd = np.array(quads)
    Um = np.zeros((nq, len(A)), dtype=np.int64)
    for n, q in enumerate(quads):
        Um[n, list(q)] = 1
    N = Um @ A
    zero = np.zeros((nq, nq), bool)
    two = np.zeros((nq, nq), bool)
    for y in range(nq):
        blk = N[:, Qd[y]]
        zero[:, y] = (blk == 0).all(1)
        two[:, y] = (blk == 2).all(1)
    compat = ~((Um @ Um.T) > 0) & ((zero & zero.T) | (two & two.T))
    through = defaultdict(list)
    for n, q in enumerate(quads):
        for a in q:
            through[a].append(n)
    sols = []
    sys.setrecursionlimit(10000)

    def dfs(cov, chosen, allowed):
        if len(chosen) == len(A) // 4:
            sols.append(list(chosen))
            return
        a = int(np.argmin(cov))
        for n in through[a]:
            if allowed[n] and not cov[Qd[n]].any():
                cov[Qd[n]] = True
                chosen.append(n)
                dfs(cov, chosen, allowed & compat[n])
                chosen.pop()
                cov[Qd[n]] = False
    dfs(np.zeros(len(A), bool), [], np.ones(nq, bool))
    return [[quads[n] for n in s] for s in sols]


def k4(A):
    A = A.astype(np.float64)
    loc = []
    for i in range(len(A)):
        nb = np.nonzero(A[i])[0]
        M = A[np.ix_(nb, nb)]
        loc.append(int(round(np.trace(M @ M @ M) / 6)))
    return sum(loc) // 4, dict(sorted(Counter(loc).items()))


def main():
    _, Q, S = matrices('A')
    comps = components(S)
    desc = []
    for c in sorted(comps, key=len):
        layers = Counter((int(u // 3 // 31), int(u % 3 + 1)) for u in c)
        desc.append((len(c), sorted({(i, a) for (i, a) in layers})))
    for n, d in desc:
        print(f'support component of S with {n} pairs: (layer, coordinate) = {d}')
    assert [n for n, _ in desc] == [93, 279, 279]
    assert desc[0][1] == [(1, 3), (2, 3), (3, 3)]
    assert sorted(d for _, d in desc[1:]) == sorted([
        sorted([(0, 1), (0, 2), (0, 3)] + [(i, 1) for i in range(1, 7)]),
        sorted([(i, 2) for i in range(1, 7)] + [(i, 3) for i in (4, 5, 6)])])
    for c in comps:
        Sc = S[np.ix_(c, c)]
        assert ((Sc != 0).sum(1) == 50).all()
        assert (Sc @ Sc == 5 * Sc + 50 * np.eye(len(c), dtype=np.int64)).all()
    print('Proposition 3.3: descriptions, 50-regularity and S_c^2 = 5 S_c + 50 I on each component')
    gQ = G(Q)
    assert gQ.count_automorphisms() == 930
    col = [1 if p in U else 0 for p in range(217)]
    assert gQ.count_automorphisms(color=col) == 465
    print('|Aut Q| = 930; the setwise stabilizer of U has order 465')
    expect = {'A': (2790, [31, 279, 558], 1953, 3, 150, 50135680),
              'B': (930, [31, 93, 186, 186, 186, 186], 217, 1, 180, 50140640)}
    gr = {}
    for v in 'AB':
        A = g6(GRAPHS / f'srg868_300_{v}.g6')
        g = G(A)
        gr[v] = g
        aut, orb, nzs, nls, r2, nk4 = expect[v]
        assert g.count_automorphisms() == aut
        assert orbits(868, g.automorphism_group()) == orb
        # site-preserving subgroup: attach one extra vertex to each fiber
        ext = g.copy()
        ext.add_vertices(217)
        ext.add_edges([(868 + p, 4 * p + t) for p in range(217) for t in range(4)])
        sp = ext.count_automorphisms(color=[0] * 868 + [1] * 217)
        kern = ext.count_automorphisms(color=[0] * 868 + list(range(1, 218)))   # fix every fiber setwise
        assert sp == 930 and kern == 2
        # the fiber-preserving automorphisms induce exactly G = <tau, mu> on the sites
        gens = [p_[:868] for p_ in ext.automorphism_group(color=[0] * 868 + [1] * 217)]
        ind = [tuple(p_[4 * q] // 4 for q in range(217)) for p_ in gens]
        grp = {tuple(range(217))}
        fr = [tuple(range(217))]
        while fr:
            x = fr.pop()
            for y in ind:
                w = tuple(y[i] for i in x)
                if w not in grp:
                    grp.add(w)
                    fr.append(w)
        tau = tuple(31 * (q // 31) + (q % 31 + 1) % 31 for q in range(217))
        PI = {0: 0, 1: 2, 2: 3, 3: 1, 4: 5, 5: 6, 6: 4}
        mu = tuple(31 * PI[q // 31] + 7 * (q % 31) % 31 for q in range(217))
        assert len(grp) == 465 and tau in grp and mu in grp
        quads = zero_sum_quads(A)
        ls = lift_structures(A, quads)
        quots = []
        for P in ls:
            where = {a: k for k, q in enumerate(P) for a in q}
            Qp = np.zeros((217, 217), dtype=np.int64)
            for a, b in zip(*np.nonzero(A)):
                Qp[where[a], where[b]] = 1
            quots.append(G(Qp).isomorphic(gQ))
        assert len(quads) == nzs and len(ls) == nls and all(quots)
        # Aut permutes the lift structures transitively
        Ls = {frozenset(P) for P in map(lambda P: [tuple(q) for q in P], ls)}
        orb = {next(iter(Ls))}
        fr = list(orb)
        while fr:
            P = fr.pop()
            for p_ in g.automorphism_group():
                img = frozenset(tuple(sorted(p_[a] for a in q)) for q in P)
                assert img in Ls
                if img not in orb:
                    orb.add(img)
                    fr.append(img)
        assert len(orb) == len(Ls)
        assert rank2(A) == r2
        tot, loc = k4(A)
        assert tot == nk4
        print(f'{v}: |Aut| = {aut}, orbits {orbits(868, g.automorphism_group())}, fiber-preserving subgroup {sp} with '
              f'kernel {kern} inducing G (465) on the sites; zero-sum 4-sets {nzs}; lift structures {nls}, all over Q, '
              f'one Aut-orbit; 2-rank {r2}; K4 {tot}, local {loc}')
    # Remark 4.2: the involution t (labels times (1,-1,-1) at layers 1..6) is an automorphism of every member
    Hl = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    P = np.array([v if v < 124 else 4 * (v // 4) + Hl.index(tuple(x * y for x, y in zip(Hl[v % 4], (1, -1, -1))))
                  for v in range(868)])
    rng = np.random.default_rng(4)
    for z in (set(), set(range(31)), set(np.nonzero(rng.integers(0, 2, 217))[0].tolist())):
        M = lift(contacts('A', z))
        assert (M[np.ix_(P, P)] == M).all()
    M = g6(GRAPHS / 'srg868_300_B.g6')
    assert (M[np.ix_(P, P)] == M).all()
    print('the involution t is an automorphism of A, B, A switched on layer 0 and a pseudo-random member (seed 4)')
    Az = lift(contacts('A', z=range(31)))
    assert G(Az).isomorphic(gr['B']) and not gr['A'].isomorphic(gr['B'])
    print('B is isomorphic to A switched on the 31 sites of layer 0, and A is not isomorphic to B')
    # Hoffman cocliques from the Delsarte cliques of Kovaľ's graph (cocliques of size 7 in Q)
    K = 1 - np.eye(217, dtype=np.int64) - Q
    sev = [tuple(c) for c in G(K).cliques(7, 7)]
    assert len(sev) == 31 and sorted(x for c in sev for x in c) == list(range(217))
    for v in 'AB':
        A = g6(GRAPHS / f'srg868_300_{v}.g6')
        for c in sev:
            idx = [4 * p + t for p in c for t in range(4)]
            assert A[np.ix_(idx, idx)].sum() == 0
    print("Kovaľ's graph has exactly 31 seven-cliques, partitioning the sites; in A and B the fibers over each "
          "form a coclique of size 28 (the Hoffman bound 868*10/310)")
    print('structure OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are disabled; run without -O')
    main()
