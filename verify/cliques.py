"""Proposition 4.3: Q has exactly one clique of size 31 (layer 0), and the common neighborhood of
sites 0 and 32 has clique number 19.  A 31-clique of Q is a Hoffman coclique of Kovaľ's graph K
(217*11/77 = 31), so every site outside it has exactly 11 neighbors in it (in K); CP-SAT enumerates all
0/1 solutions of these linear equations, with presolve on and off.  Needs ortools and python-igraph."""
import sys
from pathlib import Path
import numpy as np
import igraph as ig
from ortools.sat.python import cp_model

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import matrices  # noqa: E402

_, Q, _ = matrices('A')
K = 1 - np.eye(217, dtype=np.int64) - Q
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
    print(f'presolve {presolve}: search complete, the only 31-clique of Q is layer 0 (sites 0..30)')
# check that every 31-clique of Q is such a Hoffman coclique of K: Hoffman bound for K is 31, tight cocliques
# are exactly those with 11 neighbors from each outside vertex.  Direct check that layer 0 is a clique:
assert Q[:31, :31].sum() == 31 * 30
N = [q for q in range(217) if Q[0, q] and Q[32, q]]
w = ig.Graph.Adjacency(Q[np.ix_(N, N)].tolist(), mode='undirected').clique_number()
assert Q[0, 32] == 1 and len(N) == 105 and w == 19
print('sites 0 and 32 are adjacent in Q; their 105 common neighbors have clique number', w)
print('cliques OK')
