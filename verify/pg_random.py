"""After Proposition 4.5: pseudo-random members of the family.

  0. Exact: Gamma_{A,z} has a clique of size 31 (then exactly one) iff z is constant on layer 0.  Such a clique lies
     over layer 0 (Proposition 4.3); its labels t_x in F_2^2 solve a linear system over F_2 whose right-hand side
     changes by the coboundary of z; the system has full rank 62 and its column space meets the coboundaries only in 0.
  1. Six members (seed 31) have no clique of size 31 (direct search), as a sanity check of 0.
  2. Three members (seed 7): for each, a non-adjacent pair {0, w} lies in no coclique of size 28 (CP-SAT, INFEASIBLE
     with presolve on and off), so the complement is not the point graph of a pg(27,20,18).
Usage: python3 pg_random.py [workers]  (a few minutes on 8 cores).  Needs numpy, ortools.
"""
import sys
if not __debug__:
    raise RuntimeError('assertions are disabled; run without -O')
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rebuild import contacts, lift  # noqa: E402
from pg import decide  # noqa: E402

workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8


def cliques31(A):
    cnt = [0]

    def rec(x, chosen):
        if x == 31:
            cnt[0] += 1
            return
        for t in range(4):
            if all(A[4 * x + t, w] for w in chosen):
                chosen.append(4 * x + t)
                rec(x + 1, chosen)
                chosen.pop()
    rec(0, [])
    return cnt[0]


def rank2(X):
    X = X.copy() % 2
    r = 0
    for c in range(X.shape[1]):
        piv = next((i for i in range(r, X.shape[0]) if X[i, c]), None)
        if piv is None:
            continue
        X[[r, piv]] = X[[piv, r]]
        nz = np.nonzero(X[:, c])[0]
        X[nz[nz != r]] ^= X[r]
        r += 1
    return r


C0 = contacts('A')
L = {1: (1, 0), 2: (0, 1), 3: (1, 1)}       # l_a on the label bits (bit1, bit0) of h_t, t = 2*bit1 + bit0
rows, rhs, cob = [], [], []
for x in range(31):
    for y in range(x + 1, 31):
        a, b, e = C0[(x, y)]
        r = np.zeros(62, dtype=np.uint8)
        r[2 * x:2 * x + 2] = L[a]
        r[2 * y:2 * y + 2] ^= np.array(L[b], dtype=np.uint8)
        rows.append(r)
        rhs.append(1 if e == -1 else 0)         # adjacent iff l_a(t) + l_b(t') = [eps = -1]
        c = np.zeros(31, dtype=np.uint8)
        c[x] = c[y] = 1
        cob.append(c)
M, b0, Z = np.array(rows), np.array(rhs, dtype=np.uint8), np.array(cob)
assert rank2(M) == 62 and rank2(np.column_stack([M, b0])) == 62
assert rank2(Z) == 30 and rank2(np.hstack([M, Z])) == 92
print('exact: a clique of size 31 exists (and is unique) iff z is constant on layer 0')

rng = np.random.default_rng(31)
for k in range(6):
    z = set(np.nonzero(rng.integers(0, 2, 217))[0].tolist())
    assert cliques31(lift(contacts('A', z))) == 0
print('six pseudo-random members (seed 31): no clique of size 31')

rng = np.random.default_rng(7)
for k in range(3):
    z = set(np.nonzero(rng.integers(0, 2, 217))[0].tolist())
    C = contacts('A', z)
    A = lift(C)
    Q = np.zeros((217, 217), dtype=int)
    for (p, q) in C:
        Q[p, q] = 1
    found = None
    for w in (6, 7, 14, 15, 130, 138, 146, 186, 2, 3):
        if A[0, w]:
            continue
        if decide(C, A, Q, (0, w), workers) == 'INFEASIBLE':
            assert decide(C, A, Q, (0, w), workers, presolve=False) == 'INFEASIBLE'
            found = w
            break
    assert found is not None
    print(f'member {k} (seed 7): vertices 0 and {found} are non-adjacent and lie in no coclique of size 28')
print('pg_random OK')
