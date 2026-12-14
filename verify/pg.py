"""Proposition 4.5: Gamma_A and Gamma_B have exactly 31 cocliques of size 28 (Hoffman bound), the unions of the
fibers over the 31 Delsarte 7-cliques of Kovaľ's graph.  Hence their complements are not point graphs of a
partial geometry pg(27,20,18), which would need 651 lines (Delsarte 28-cliques), 21 through every point.

Steps (usage: python3 pg.py A|B [workers]; about 10 minutes for A and 20 for B on 8 cores):
  1. Over layer 0 the graph has exactly one clique of size 31, D0 (label h_0 at every site of layer 0).
     A clique of size 31 and a coclique of size 28 meet in exactly one vertex (31 * 28 = 868 and the
     clique-coclique bound is tight), so every 28-coclique contains exactly one vertex of D0.
  2. Aut acts transitively on D0, so it suffices to find the 28-cocliques through u = vertex 0 = (site 0, h_0).
  3. For each orbit of the stabilizer of u on the 567 non-neighbors w of u, CP-SAT decides whether some 28-coclique
     contains {u, w} (exact model with redundant site-profile and eigenvector equations; INFEASIBLE rechecked with
     presolve off).  The coverable w form exactly the 27 other vertices of the full-site coclique through u, so
     that coclique is the only one through u, and there are exactly 31 in all.
Needs numpy, python-igraph, ortools.
"""
import sys
from pathlib import Path
import numpy as np
import igraph as ig
from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import contacts, lift, H  # noqa: E402


def model(C, A, Q, fixed):
    K = 1 - np.eye(217, dtype=int) - Q
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f'x{v}') for v in range(868)]
    mv = []
    for p in range(217):
        # m_p = 3 is impossible: three labels take both signs of every coordinate, so all 150 Q-neighbor fibers
        # would be empty, against sum_{q ~ p} m_q = 20 - 5 m_p = 5.  So m_p is 0, 1, 2 or 4.
        b = {v: m.NewBoolVar('') for v in (0, 1, 2, 4)}
        m.AddExactlyOne(b.values())
        mp = sum(x[4 * p + t] for t in range(4))
        m.Add(mp == sum(v * b[v] for v in (1, 2, 4)))
        mv.append(mp)
    m.Add(sum(x) == 28)
    for p in range(217):                       # site profile: (Q + 5I) m = 20 * 1, i.e. K m = 4m + 8
        m.Add(sum(mv[q] for q in np.nonzero(K[p])[0]) == 4 * mv[p] + 8)
        m.Add(sum(mv[q] for q in np.nonzero(Q[p])[0]) == 20 - 5 * mv[p])
    m.Add(sum(mv[p] for p in range(31)) == 4)  # layer 0 is a Hoffman coclique of K
    for (p, q) in C:                           # coclique
        if p < q:
            for t in range(4):
                for u in range(4):
                    if A[4 * p + t, 4 * q + u]:
                        m.AddBoolOr([x[4 * p + t].Not(), x[4 * q + u].Not()])
    y = {(p, a): sum(H[t][a - 1] * x[4 * p + t] for t in range(4)) for p in range(217) for a in (1, 2, 3)}
    rows = {}
    for (p, q), (a, b, e) in C.items():
        rows.setdefault((p, a), []).append((e, (q, b)))
    for key, lst in rows.items():              # S y = -5 y
        m.Add(sum(e * y[k] for e, k in lst) + 5 * y[key] == 0)
    for v in range(868):                       # Hoffman: outside vertices have 10 neighbors in the coclique
        m.Add(sum(x[u] for u in np.nonzero(A[v])[0]) == 10).OnlyEnforceIf(x[v].Not())
    for v in fixed:
        m.Add(x[v] == 1)
    return m


def decide(C, A, Q, fixed, workers, presolve=True):
    s = cp_model.CpSolver()
    s.parameters.num_workers = workers
    s.parameters.cp_model_presolve = presolve
    return s.StatusName(s.Solve(model(C, A, Q, fixed)))


def main():
    v = sys.argv[1]
    workers = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    C = contacts(v)
    A = lift(C)
    Q = np.zeros((217, 217), dtype=int)
    for (p, q) in C:
        Q[p, q] = 1
    # 1. cliques of size 31 over layer 0 (a clique meets each fiber at most once and projects into layer 0)
    sols = []

    def rec(x, chosen):
        if x == 31:
            sols.append(list(chosen))
            return
        for t in range(4):
            if all(A[4 * x + t, w] for w in chosen):
                chosen.append(4 * x + t)
                rec(x + 1, chosen)
                chosen.pop()
    rec(0, [])
    D0 = [4 * x for x in range(31)]
    assert sols == [D0]
    print(f'{v}: the only clique of size 31 is D0 = (layer-0 sites, label h_0)')
    g = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    par = list(range(868))

    def f(a):
        while par[a] != a:
            par[a] = par[par[a]]
            a = par[a]
        return a
    for p in g.automorphism_group():
        for i, j in enumerate(p):
            a, b = f(i), f(j)
            if a != b:
                par[a] = b
    orb0 = sorted(i for i in range(868) if f(i) == f(0))
    assert orb0 == D0
    print(f'{v}: Aut acts transitively on D0')
    col = [0] * 868
    col[0] = 1
    par = list(range(868))
    for p in g.automorphism_group(color=col):
        for i, j in enumerate(p):
            a, b = f(i), f(j)
            if a != b:
                par[a] = b
    classes = {}
    for w in range(1, 868):
        if not A[0, w]:
            classes.setdefault(f(w), []).append(w)
    coverable = []
    for cls in sorted(classes.values(), key=lambda c: c[0]):
        w = cls[0]
        st = decide(C, A, Q, (0, w), workers)
        if st == 'INFEASIBLE':
            st2 = decide(C, A, Q, (0, w), workers, presolve=False)
            assert st2 == 'INFEASIBLE', st2
        else:
            assert st in ('OPTIMAL', 'FEASIBLE'), st
            coverable += cls
        print(f'  partner orbit of size {len(cls)} (w = {w}, site {w // 4}): {st}', flush=True)
    full = sorted(4 * p + t for p in range(0, 217, 31) for t in range(4))
    assert sorted([0] + coverable) == full
    norb, ncov = len(classes), sum(1 for c in classes.values() if c[0] in coverable)
    assert (norb, ncov) == {'A': (10, 2), 'B': (25, 5)}[v], (norb, ncov)
    print(f'{v}: {norb} partner orbits, {ncov} of them coverable')
    print(f'{v}: the coverable partners of vertex 0 are the other 27 vertices of the full-site coclique over '
          f'sites 0, 31, ..., 186; so {v} has exactly 31 cocliques of size 28 and is not the complement of the '
          f'point graph of a pg(27,20,18)')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are disabled; run without -O')
    main()
