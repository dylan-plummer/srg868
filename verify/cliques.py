"""Proposition 4.3: Q has exactly one clique of size 31, layer 0 (sites 0..30).

A 31-clique of Q is a coclique of size 31 in Kovaľ's graph K, which attains the Hoffman bound 217*11/77, so every
site outside it has exactly 11 K-neighbors in it.  The 31 seven-cliques of K partition the sites, so such a coclique
is a transversal of them.
  1. Solver-free: depth-first search over the transversals, pruned by "no site has more than 11 K-neighbors in the
     chosen set".
  2. Second check: CP-SAT enumeration of the 0/1 solutions of the linear Hoffman conditions, presolve on and off.
Needs numpy, python-igraph, ortools.
"""
import sys
if not __debug__:
    raise RuntimeError('assertions are disabled; run without -O')
from pathlib import Path
import numpy as np
import igraph as ig
from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import matrices  # noqa: E402

_, Q, _ = matrices('A')
K = 1 - np.eye(217, dtype=np.int64) - Q
cl = sorted(tuple(c) for c in ig.Graph.Adjacency(K.tolist(), mode='undirected').cliques(7, 7))
assert len(cl) == 31 and sorted(x for c in cl for x in c) == list(range(217))

nodes = [0]
sols = []
cnt = np.zeros(217, dtype=np.int64)


def dfs(i, chosen):
    nodes[0] += 1
    if i == 31:
        sols.append(sorted(chosen))
        return
    for p in cl[i]:
        if any(K[p, q] for q in chosen):
            continue
        cnt[:] += K[p]
        if not (cnt > 11).any():
            chosen.append(p)
            dfs(i + 1, chosen)
            chosen.pop()
        cnt[:] -= K[p]


dfs(0, [])
assert sols == [list(range(31))]
print(f'transversal search: the only coclique of size 31 in K is layer 0 ({nodes[0]} nodes)')

for presolve in (True, False):
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f'x{p}') for p in range(217)]
    m.Add(sum(x) == 31)
    for p in range(217):
        nb = [x[q] for q in np.nonzero(K[p])[0]]
        m.Add(sum(nb) == 0).OnlyEnforceIf(x[p])
        m.Add(sum(nb) == 11).OnlyEnforceIf(x[p].Not())

    class CB(cp_model.CpSolverSolutionCallback):
        def __init__(s):
            super().__init__()
            s.sols = []

        def on_solution_callback(s):
            s.sols.append([p for p in range(217) if s.Value(x[p])])
    cb = CB()
    sol = cp_model.CpSolver()
    sol.parameters.enumerate_all_solutions = True
    sol.parameters.num_workers = 1
    sol.parameters.cp_model_presolve = presolve
    st = sol.Solve(m, cb)
    assert sol.StatusName(st) == 'OPTIMAL' and cb.sols == [list(range(31))], (sol.StatusName(st), len(cb.sols))
    print(f'CP-SAT (presolve {presolve}): search complete, the only 31-clique of Q is layer 0')
assert Q[:31, :31].sum() == 31 * 30
print('cliques OK')
