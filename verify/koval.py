"""The base graph Q (Section 3): Q is the complement of Kovaľ's srg(217,66,15,22) of [Kov217],
Definition 2.1, after exchanging his layers 2 <-> 3 and 5 <-> 6 (vertex (x, j) there is site (j, x) here).

Rebuilds his graph from his Definition 2.1 (cyclotomic classes of order 6 in F_31), checks that it is
an srg(217,66,15,22) and compares.  Optional argument: path to his graph6 file, compared up to isomorphism.
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import matrices  # noqa: E402


def C(r):
    return {(r * c) % 31 for c in (1, 2, 4, 8, 16)}


def koval_definition():
    Z = {0}
    S = {}
    S[0, 1] = Z | C(5) | C(15); S[0, 2] = Z | C(7) | C(11); S[0, 3] = Z | C(1) | C(3)
    S[1, 1] = C(1) | C(15);     S[1, 2] = Z | C(7);         S[1, 3] = Z | C(11)
    S[1, 4] = Z | C(3) | C(7);  S[1, 5] = Z | C(3) | C(5);  S[1, 6] = Z | C(5) | C(15)
    S[2, 2] = C(5) | C(11);     S[2, 3] = Z | C(1);         S[2, 4] = Z | C(7) | C(11)
    S[2, 5] = Z | C(1) | C(15); S[2, 6] = Z | C(7) | C(15)
    S[3, 3] = C(3) | C(7);      S[3, 4] = Z | C(1) | C(11); S[3, 5] = Z | C(1) | C(3); S[3, 6] = Z | C(5) | C(11)
    for j in (1, 2, 3):
        S[0, j + 3] = S[0, j]
    for i, j in [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]:
        S[i + 3, j + 3] = S[i, j]
    S[0, 0] = set()
    for (i, j), s in list(S.items()):
        if i != j:
            S[j, i] = {(-d) % 31 for d in s}
    K = np.zeros((217, 217), dtype=np.int64)
    for j in range(7):
        for k in range(7):
            for x in range(31):
                for y in range(31):
                    if (j, x) != (k, y) and (y - x) % 31 in S[j, k]:
                        K[31 * j + x, 31 * k + y] = 1
    return K


def main():
    K = koval_definition()
    I, J = np.eye(217, dtype=np.int64), np.ones((217, 217), dtype=np.int64)
    assert (K == K.T).all() and (K @ K == 66 * I + 15 * K + 22 * (J - I - K)).all()
    print("Kovaľ's Definition 2.1 gives an srg(217,66,15,22)")
    _, Q, _ = matrices('A')
    swap = {2: 3, 3: 2, 5: 6, 6: 5}
    P = np.array([31 * swap.get(p // 31, p // 31) + p % 31 for p in range(217)])
    assert (J - I - Q == K[np.ix_(P, P)]).all()
    assert not (J - I - Q == K).all()
    print('Q = complement of his graph with layers 2<->3 and 5<->6 exchanged (and not without the exchange)')
    if len(sys.argv) > 1:
        import igraph as ig
        from g6io import g6
        F = g6(sys.argv[1])
        G = lambda M: ig.Graph.Adjacency((M > 0).tolist(), mode='undirected')
        assert G(F).isomorphic(G(J - I - Q))
        print('complement of Q is isomorphic to the graph in', Path(sys.argv[1]).name)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are disabled; run without -O')
    main()
