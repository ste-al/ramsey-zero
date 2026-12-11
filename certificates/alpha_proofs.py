"""Symmetry-reduced proofs that a vertex-transitive base graph has no independent k-set.

check_copies.py uses these for the large bases (108 to 410 vertices), where a plain complete search would take days.
Both methods split the question into subproblems "is there an independent (k-2)-set among these candidates?" and
answer each with RamseyZero's complete search (ramsey_zero.core.find_independent_set), so "none" for every
subproblem is a proof.

circulant(n, S, k)
    G = C_n(S): x ~ y when x - y is in S (mod n).  The maps x -> m*x + t, with m in M = {m coprime to n : m*S = S},
    are automorphisms.  Take an independent k-set J.  Among all its images under these maps pick one whose smallest
    cyclic distance g between two of its elements is as small as possible, translated so that it contains 0 and g.
    Every image m*J also has smallest distance >= g, so no difference inside J lies in D_g = M*{+-1, ..., +-(g-1)};
    also g is not in S or D_g, and k*g <= n.  So J - {0, g} is an independent (k-2)-set of C_n(S + D_g) among the
    common non-neighbours of 0 and g.  One subproblem for each such g.

vertex_transitive(A, k, generators)
    The generators must be automorphisms (checked) generating a transitive group Gamma (checked).  Orbitals are the
    orbits of Gamma on ordered pairs of distinct vertices.  A permutation rho whose cycles all have one length m
    (right multiplication by an element of largest order when Gamma acts regularly, otherwise a semiregular element
    of Gamma; it need not be an automorphism) ranks the orbitals of non-adjacent pairs: first those meeting the pairs
    (x, rho^(+-1)(x)), then (x, rho^(+-2)(x)), ..., up to the first j* with (n/m) * floor(m/(j*+1)) < k, but at
    most m/2.  An independent k-set either has a pair in a ranked orbital -- take the lowest rank q it meets and an
    element of Gamma carrying that pair to the representative (0, r_q); the image contains 0 and r_q and no pair of
    lower rank -- or it has none, and then it holds at most floor(m/(j*+1)) vertices of each rho-cycle.
    One subproblem for each ranked orbital q: G plus all pairs of lower rank, common non-neighbours of 0 and r_q;
    and, only when (n/m) * floor(m/(j*+1)) >= k, one more: G plus all ranked pairs, no vertex fixed.

Both were checked against plain complete search on random circulants (with and without extra multipliers), on
Cayley graphs of dihedral groups and of Z_p x| Z_q, and on the extremal circulant (3,k)-graphs for k <= 24.
"""
import math
import time

import numpy as np

from ramsey_zero.core import TIMEOUT, find_independent_set


def circulant_graph(n, D):
    a = np.zeros((n, n), dtype=np.int8)
    for d in D:
        for i in range(n):
            a[i, (i + d) % n] = a[(i + d) % n, i] = 1
    return a


def multipliers(n, S):
    return [m for m in range(1, n) if math.gcd(m, n) == 1 and {m * s % n for s in S} == S]


def circulant(n, S, k, time_limit=None, log=lambda line: None):
    """'PROVED' (C_n(S) has no independent k-set), 'FOUND' (it has one) or 'TIMEOUT'."""
    S = {s % n for s in S} | {(-s) % n for s in S}
    M = multipliers(n, S)
    log(f"circulant on Z{n}, k = {k}: multipliers {M}")
    status = "PROVED"
    for g in range(1, n // k + 1):
        D = {(sign * m * j) % n for m in M for j in range(1, g) for sign in (1, -1)}
        if g in S or g in D:
            continue
        adj = circulant_graph(n, S | D)
        cand = (adj[0] == 0) & (adj[g] == 0)
        cand[[0, g]] = False
        t = time.time()
        r = find_independent_set(adj, k - 2, cand=cand, time_limit=time_limit)
        if r is TIMEOUT:
            log(f"  g = {g}: {int(cand.sum())} candidates: TIMEOUT after {time.time() - t:.0f}s")
            status = "TIMEOUT"
        elif r is not None:
            log(f"  g = {g}: independent {k}-set {sorted([0, g] + list(r))}")
            return "FOUND"
        else:
            log(f"  g = {g}: {int(cand.sum())} candidates: none ({time.time() - t:.1f}s)")
    return status


def _cycles(p):
    n = len(p)
    seen = np.zeros(n, dtype=bool)
    out = []
    for s in range(n):
        if not seen[s]:
            c, x = 0, s
            while not seen[x]:
                seen[x] = True
                x = p[x]
                c += 1
            out.append(c)
    return out


def _group(gens, n, limit):
    """All elements of <gens> (as arrays), or None when there are more than limit."""
    seen = {tuple(range(n))}
    frontier = out = [np.arange(n)]
    out = list(out)
    while frontier:
        new = []
        for e in frontier:
            for g in gens:
                h = g[e]
                t = tuple(h.tolist())
                if t not in seen:
                    seen.add(t)
                    new.append(h)
                    out.append(h)
                    if len(out) > limit:
                        return None
        frontier = new
    return out


def _orbitals(gens, n):
    parent = list(range(n * n))

    def find(a):
        root = a
        while parent[root] != root:
            root = parent[root]
        while parent[a] != root:
            parent[a], a = root, parent[a]
        return root

    for g in gens:
        g = g.tolist()
        for x in range(n):
            gx = g[x]
            for y in range(n):
                if x != y:
                    a, b = find(x * n + y), find(gx * n + g[y])
                    if a != b:
                        parent[max(a, b)] = min(a, b)
    return np.array([find(i) for i in range(n * n)]).reshape(n, n)


def vertex_transitive(A, k, generators, time_limit=None, log=lambda line: None):
    """'PROVED' (A has no independent k-set), 'FOUND' (it has one) or 'TIMEOUT'."""
    A = (np.asarray(A) != 0).astype(np.int8)
    n = A.shape[0]
    gens = [np.asarray(g, dtype=np.int64) for g in generators]
    for g in gens:
        if sorted(g.tolist()) != list(range(n)) or not np.array_equal(A[np.ix_(g, g)], A):
            raise ValueError("a generator is not an automorphism")
    orbit, frontier = {0}, [0]
    while frontier:
        frontier = [y for y in {int(g[x]) for x in frontier for g in gens} if y not in orbit]
        orbit.update(frontier)
    if len(orbit) != n:
        raise ValueError("the generators do not act transitively")
    C = _orbitals(gens, n)
    group = _group(gens, n, limit=100 * n)
    if group is not None and len(group) == n:
        by_image = {int(e[0]): e for e in group}
        h = max(group, key=lambda e: max(_cycles(e)))
        rho = np.array([by_image[x][int(h[0])] for x in range(n)])
    else:
        pool = list(group) if group is not None else list(gens)
        if group is None:
            rng = np.random.default_rng(1)
            for _ in range(3000):
                e = np.arange(n)
                for i in rng.integers(0, len(gens), size=int(rng.integers(1, 12))):
                    e = gens[i][e]
                pool.append(e)
        semi = [e for e in pool if len(set(_cycles(e))) == 1 and _cycles(e)[0] > 1]
        rho = max(semi, key=lambda e: _cycles(e)[0]) if semi else np.roll(np.arange(n), -1)
    m = _cycles(rho)[0]
    assert set(_cycles(rho)) == {m} and m > 1
    # a set with no pair (x, rho^(+-i)(x)), i <= j, has at most floor(m/(j+1)) vertices on each rho-cycle (j < m);
    # j stops at m // 2, where every pair inside a cycle is covered
    jstar = 1
    while jstar < m // 2 and (n // m) * (m // (jstar + 1)) >= k:
        jstar += 1
    packing = (n // m) * (m // (jstar + 1))
    ranked, fwd, back, inv = [], np.arange(n), np.arange(n), np.argsort(rho)
    for _ in range(jstar):
        fwd, back = rho[fwd], inv[back]
        for x in range(n):
            for y in (int(fwd[x]), int(back[x])):
                if not A[x, y] and C[x, y] not in ranked:
                    ranked.append(C[x, y])
    log(f"vertex-transitive, n = {n}, k = {k}: group of order {len(group) if group is not None else '> ' + str(100 * n)}, "
        f"rho-cycles of length {m}, j* = {jstar}, {len(ranked)} ranked orbitals, counting bound {packing}")
    adj = A.copy()
    status = "PROVED"
    for q, o in enumerate(ranked):
        r = int(np.nonzero(C[0] == o)[0][0])
        cand = (adj[0] == 0) & (adj[r] == 0)
        cand[[0, r]] = False
        t = time.time()
        res = find_independent_set(adj, k - 2, cand=cand, time_limit=time_limit)
        if res is TIMEOUT:
            log(f"  orbital {q + 1} (0, {r}): {int(cand.sum())} candidates: TIMEOUT after {time.time() - t:.0f}s")
            status = "TIMEOUT"
        elif res is not None:
            log(f"  orbital {q + 1}: independent {k}-set {sorted([0, r] + list(res))}")
            return "FOUND"
        else:
            log(f"  orbital {q + 1} (0, {r}): {int(cand.sum())} candidates: none ({time.time() - t:.1f}s)")
        xs, ys = np.nonzero(C == o)
        adj[xs, ys] = 1
        adj[ys, xs] = 1
    if packing >= k:     # the counting bound does not exclude sets avoiding every ranked orbital: search for them
        t = time.time()
        res = find_independent_set(adj, k, time_limit=time_limit)
        if res is TIMEOUT:
            log(f"  sets with no ranked pair: TIMEOUT after {time.time() - t:.0f}s")
            status = "TIMEOUT"
        elif res is not None:
            log(f"  independent {k}-set with no ranked pair {list(res)}")
            return "FOUND"
        else:
            log(f"  sets with no ranked pair: none ({time.time() - t:.1f}s)")
    return status
