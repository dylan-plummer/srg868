"""Independent rebuild of the graphs from the note (Table 1, Lemma 2.1).

Written from the text of the note only; imports nothing from construct/.
Checks Proposition 3.1 (G-invariance, seven orbits, S^2 = 5S + 50I), Q^2 = 50I + 5Q + 100J,
the decomposition A ~ 2Q + 2S of Lemma 2.1, A^2 = 200I + 10A + 100J, and that the lift of
Table 1 equals the graph files bit for bit (graph B: the variant of Remark 3.2).
Also usable as a module: contacts(variant, z), matrices(variant, z), lift(contacts).
"""
import sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from g6io import g6  # noqa: E402

GRAPHS = HERE.parent / 'graphs'

# Table 1: (i, j) -> {d: "eab"}.  Contact between (i, x) and (j, x + d), coordinate a at the
# first site, b at the second, sign e.
TABLE = {
    (0, 0): {1: '+31'},
    (0, 1): {1: '+21', 3: '+11', 7: '-21', 11: '-11'},
    (0, 4): {1: '+11', 3: '+31', 7: '-11', 11: '-31'},
    (1, 1): {3: '-33', 5: '+33'},
    (1, 3): {1: '+33', 3: '+11', 5: '-33', 11: '+33', 15: '+22'},
    (1, 4): {1: '+22', 5: '-22', 11: '-11', 15: '+11'},
    (1, 5): {1: '+23', 3: '-22', 7: '-23', 11: '+22'},
    (1, 6): {1: '-11', 7: '+11', 11: '+23', 15: '-23'},
    (4, 4): {3: '+23', 5: '-32'},
    (4, 6): {1: '-23', 3: '+33', 5: '+23', 11: '+11', 15: '+22'},
}
PI = {0: 0, 1: 2, 2: 3, 3: 1, 4: 5, 5: 6, 6: 4}          # (1 2 3)(4 5 6) on layers
ROT = {1: 2, 2: 3, 3: 1}                                # (1 2 3) on coordinates at layer 0
H = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]  # vertex labels h_0..h_3


def site(i, x):
    return 31 * i + x % 31


def mu(i, x, a):
    """The generator mu of G on (site, coordinate): (i,x,a) -> (pi i, 7x, a'), a' rotated at layer 0."""
    return PI[i], 7 * x % 31, (ROT[a] if i == 0 else a)


def contacts(variant='A', z=()):
    """{(p, q): (a, b, eps)} for all ordered pairs of adjacent sites; z = switched sites."""
    z = set(z)
    C = {}
    for (i0, j0), row in TABLE.items():
        for d0, e in row.items():
            eps = 1 if e[0] == '+' else -1
            a0, b0 = int(e[1]), int(e[2])
            if variant == 'B' and {a0, b0} == {2, 3}:
                eps = -eps
            # G-orbit: mu^k (k = 0..14) composed with translations
            for x0 in range(31):
                i, x, a = i0, x0, a0
                j, y, b = j0, x0 + d0, b0
                for _ in range(15):
                    p, q = site(i, x), site(j, y)
                    for key, val in (((p, q), (a, b, eps)), ((q, p), (b, a, eps))):
                        if key in C:
                            raise SystemExit(f'two contacts on the site pair {key}')
                        C[key] = val
                    i, x, a = mu(i, x, a)
                    j, y, b = mu(j, y, b)
    if z:
        C = {(p, q): (a, b, e * (-1 if (p in z) != (q in z) else 1)) for (p, q), (a, b, e) in C.items()}
    return C


def matrices(variant='A', z=()):
    C = contacts(variant, z)
    Q = np.zeros((217, 217), dtype=np.int64)
    S = np.zeros((651, 651), dtype=np.int64)
    for (p, q), (a, b, eps) in C.items():
        Q[p, q] = 1
        S[3 * p + a - 1, 3 * q + b - 1] = eps
    return C, Q, S


def lift(C):
    A = np.zeros((868, 868), dtype=np.int64)
    for (p, q), (a, b, eps) in C.items():
        for t, h in enumerate(H):
            for u, k in enumerate(H):
                if h[a - 1] * k[b - 1] == eps:
                    A[4 * p + t, 4 * q + u] = 1
    return A


def g_orbits():
    """Orbits of G = <tau, mu> on the 651 pairs (site, coordinate)."""
    par = list(range(651))

    def f(u):
        while par[u] != u:
            par[u] = par[par[u]]
            u = par[u]
        return u
    for i in range(7):
        for x in range(31):
            for a in (1, 2, 3):
                u = 3 * site(i, x) + a - 1
                for (j, y, b) in ((i, x + 1, a), mu(i, x, a)):
                    w = 3 * site(j, y) + b - 1
                    par[f(u)] = f(w)
    orb = {}
    for u in range(651):
        orb.setdefault(f(u), []).append(u)
    return list(orb.values())


def main():
    I217, J217 = np.eye(217, dtype=np.int64), np.ones((217, 217), dtype=np.int64)
    I651 = np.eye(651, dtype=np.int64)
    I868, J868 = np.eye(868, dtype=np.int64), np.ones((868, 868), dtype=np.int64)
    orbs = g_orbits()
    print('G has', len(orbs), 'orbits on the 651 pairs, of sizes', sorted(len(o) for o in orbs))
    assert sorted(len(o) for o in orbs) == [93] * 7
    rng = np.random.default_rng(868)
    for v in 'AB':
        C, Q, S = matrices(v)
        assert len(C) == 2 * 16275, len(C)
        assert (Q == Q.T).all() and (S == S.T).all() and not Q.trace() and not S.trace()
        assert (Q @ Q == 50 * I217 + 5 * Q + 100 * J217).all()
        S2 = S @ S
        reps = [o[0] for o in orbs]
        assert all((S2[r] == 50 * I651[r] + 5 * S[r]).all() for r in reps)   # the seven rows
        assert (S2 == 50 * I651 + 5 * S).all()                                  # and all rows
        assert ((S != 0).sum(1) == 50).all()
        # G-invariance of S
        perm_t = [3 * site(p // 3 // 31, p // 3 % 31 + 1) + p % 3 for p in range(651)]
        perm_m = []
        for p in range(651):
            i, x, a = mu(p // 3 // 31, p // 3 % 31, p % 3 + 1)
            perm_m.append(3 * site(i, x) + a - 1)
        for P in (np.array(perm_t), np.array(perm_m)):
            T = np.zeros((651, 651), dtype=np.int64)
            T[np.ix_(P, P)] = S
            assert (T == S).all()
        A = lift(C)
        assert (A == A.T).all() and not A.trace() and (A.sum(1) == 300).all()
        # Lemma 2.1: in the basis e_0 = 1/2, e_a = f_a/2 of each fiber, A = 2Q + 2S
        W = np.array([[1, 1, 1, 1]] + [[h[a] for h in H] for a in range(3)]) / 2.0
        T = np.kron(np.eye(217), W)
        Ah = T @ A @ T.T
        i0 = [4 * p for p in range(217)]
        ic = [4 * p + a for p in range(217) for a in (1, 2, 3)]
        assert np.allclose(Ah[np.ix_(i0, i0)], 2 * Q) and np.allclose(Ah[np.ix_(ic, ic)], 2 * S)
        assert np.allclose(Ah[np.ix_(i0, ic)], 0)
        assert (A @ A == 200 * I868 + 10 * A + 100 * J868).all()
        G300, G567 = g6(GRAPHS / f'srg868_300_{v}.g6'), g6(GRAPHS / f'srg868_567_{v}.g6')
        assert (G300 == A).all(), f'graphs/srg868_300_{v}.g6 differs from the rebuild'
        assert (G567 == J868 - I868 - A).all(), f'graphs/srg868_567_{v}.g6 is not the complement'
        print(f'{v}: Q^2, S^2 (7 orbit rows and all rows), G-invariance, A = 2Q + 2S, '
              f'A^2 = 200I + 10A + 100J; both graph files match')
        # random switchings (Theorem 5.1): still strongly regular
        for _ in range(3):
            z = set(np.nonzero(rng.integers(0, 2, 217))[0].tolist())
            Az = lift(contacts(v, z))
            assert (Az @ Az == 200 * I868 + 10 * Az + 100 * J868).all()
        print(f'{v}: three pseudo-random switchings A_z (seed 868) are strongly regular')
    # Remark 3.2: S_B negates exactly the 3720 contacts in the G-orbits of the eight {2,3} entries; the 155 further
    # {2,3}-contacts inside layer 0 (images of the entry 31) keep their sign, and negating them too breaks S^2 = 5S + 50I
    CA, CB = contacts('A'), contacts('B')
    diff = {frozenset(k) for k in CA if CA[k][2] != CB[k][2]}
    allc = {frozenset(k) for k, (a, b, e) in CA.items() if {a, b} == {2, 3}}
    assert len(diff) == 3720 and len(allc) == 3875 and diff <= allc
    assert all(k[0] // 31 == 0 and k[1] // 31 == 0 for k in (tuple(x) for x in allc - diff))
    _, _, S = matrices('A')
    for k in allc:
        p, q = tuple(k)
        a, b, e = CA[(p, q)]
        S[3 * p + a - 1, 3 * q + b - 1] *= -1
        S[3 * q + b - 1, 3 * p + a - 1] *= -1
    assert not (S @ S == 50 * I651 + 5 * S).all()
    print('Remark 3.2: S_B negates the 3720 contacts of the eight {2,3} entries; negating all 3875 {2,3}-contacts fails')
    # Proposition 3.3: each table entry joins two pairs of the same component set
    sets = [{(i, 3) for i in (1, 2, 3)},
            {(0, 1), (0, 2), (0, 3)} | {(i, 1) for i in range(1, 7)},
            {(i, 2) for i in range(1, 7)} | {(i, 3) for i in (4, 5, 6)}]
    for (i, j), row in TABLE.items():
        for d, e in row.items():
            a, b = int(e[1]), int(e[2])
            assert any((i, a) in X and (j, b) in X for X in sets), (i, j, d, e)
    print('Proposition 3.3: every entry of Table 1 joins two pairs of the same component set')
    # the rotation direction matters: 1 -> 3 -> 2 -> 1 at layer 0 does not give S^2 = 5S + 50I
    global ROT
    keep, ROT = ROT, {1: 3, 3: 2, 2: 1}
    _, _, S = matrices('A')          # no two contacts collide with this rotation either
    assert not (S @ S == 50 * I651 + 5 * S).all()
    ROT = keep
    print('the opposite rotation on layer 0 does not give S^2 = 5S + 50I')
    print('rebuild OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions are disabled; run without -O')
    main()
