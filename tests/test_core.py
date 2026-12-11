"""Correctness tests. Run:  python tests/test_core.py   (or  python -m pytest -q tests)"""
import itertools
import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from ramsey_zero import (Engine, ExactSearch, OrbitSearch, abelian_group, block_circulant_space,
                         cayley_space, circulant_space, count_monochromatic, cyclic_group,
                         extension_space, full_space, metacyclic_group, save_coloring, solve,
                         symmetric_catalogue, upper_bound, verify, vertex_counts)
from ramsey_zero import known
from ramsey_zero.learner import OrbitPolicy, color_permutations
from ramsey_zero.solver import Config, RamseyZero
from ramsey_zero.spaces import (_closure, _orbits_slow, cyclotomic_spaces, field_group,
                                groups_of_order, multiplier_candidates)

RNG = np.random.default_rng(12345)


def rand_col(n, r):
    col = RNG.integers(0, r, size=(n, n)).astype(np.int8)
    col = np.triu(col, 1)
    col = col + col.T
    np.fill_diagonal(col, -1)
    return col


def brute_counts(col, ks):
    n = col.shape[0]
    out = []
    for c, k in enumerate(ks):
        out.append(sum(all(col[a, b] == c for a, b in itertools.combinations(S, 2))
                       for S in itertools.combinations(range(n), k)))
    return out


def weak_space(n, m):
    f = n % m
    return cayley_space(cyclic_group(m), blocks=(n - f) // m, fixed=f, sym=False)


# ------------------------------------------------------------------ counting kernels
def test_counter_matches_brute_force():
    for _ in range(40):
        n = int(RNG.integers(4, 13))
        r = int(RNG.integers(2, 4))
        ks = [int(RNG.integers(2, 8)) for _ in range(r)]
        col = rand_col(n, r)
        if r == 2 and RNG.random() < 0.5:  # skewed colourings: dense colour, large cliques
            col = np.where(RNG.random((n, n)) < 0.8, 0, 1).astype(np.int8)
            col = np.triu(col, 1)
            col = col + col.T
            np.fill_diagonal(col, -1)
        assert count_monochromatic(col, ks).tolist() == brute_counts(col, ks)


def test_large_forbidden_clique_in_local_search():
    sp = circulant_space(67)
    e = Engine(67, [67, 3], seed=2)
    e.set_space(sp)
    assert e.set_coloring(sp.coloring_from_x(np.zeros(sp.V)))
    assert e.counts().tolist() == [1, 0]
    assert e.search(maxit=1, nsample=1, time_limit=None).solved
    assert count_monochromatic(e.best(), [67, 3]).tolist() == [0, 0]


def test_vertex_counts():
    for _ in range(10):
        n, ks = 11, [3, 4]
        col = rand_col(n, 2)
        vc = vertex_counts(col, ks)
        for v in range(n):
            keep = [u for u in range(n) if u != v]
            removed = count_monochromatic(col, ks) - count_monochromatic(col[np.ix_(keep, keep)], ks)
            assert vc[:, v].tolist() == removed.tolist()


# ------------------------------------------------------------------ groups and spaces
def test_groups_act_regularly():
    for m in (6, 8, 12, 16, 18, 20, 21, 27):
        for G in groups_of_order(m, limit=99):
            assert len(_closure(m, G.gens)) == m, G.name
    assert [g.name for g in groups_of_order(16, limit=99)][:5] == ["Z16", "Z8xZ2", "Z4xZ4", "Z4xZ2xZ2", "Z2xZ2xZ2xZ2"]
    assert len(_closure(27, field_group(27).gens)) == 27


def test_vectorised_orbits_equal_reference():
    for G, b, f in ((cyclic_group(17), 1, 0), (cyclic_group(7), 3, 1), (abelian_group([4, 4]), 3, 2),
                    (metacyclic_group(7, 3, 2), 2, 0), (cyclic_group(2), 9, 1)):
        sp = cayley_space(G, blocks=b, fixed=f)
        m, n = G.order, sp.n
        gens = []
        for g in G.gens:
            lifted = np.arange(n)
            for i in range(b):
                lifted[i * m:(i + 1) * m] = i * m + g
            gens.append(lifted)
        ref, reps, rsz, _ = _orbits_slow(n, gens)
        assert len(ref) == sp.V and all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(sp.orbits, ref))
        assert list(sp.reps) == list(reps) and list(sp.rsz) == list(rsz)


def test_symmetric_formula_equals_full_count():
    spaces = [circulant_space(17), circulant_space(22), circulant_space(41, (10,)),
              block_circulant_space(7, 3), block_circulant_space(6, 2, fixed=1),
              block_circulant_space(5, 3, fixed=2, multipliers=(2,)),
              cayley_space(abelian_group([4, 4])), cayley_space(abelian_group([2, 2, 2, 2])),
              cayley_space(metacyclic_group(7, 3, 2)), cayley_space(metacyclic_group(9, 2, 8)),
              cayley_space(abelian_group([4, 4]), blocks=3, fixed=2),
              cayley_space(metacyclic_group(5, 2, 4), blocks=2, fixed=1),
              cayley_space(field_group(27))] + [s for s, _ in cyclotomic_spaces(16)]
    for sp in spaces:
        for ks in ([3, 3], [4, 4], [3, 5], [4, 5], [3, 3, 3], [3, 7], [5, 6]):
            e = Engine(sp.n, ks, seed=1)
            e.set_space(sp)
            for _ in range(3):
                col = sp.coloring_from_x(RNG.integers(0, len(ks), size=sp.V))
                e.set_coloring(col)
                assert e.counts().tolist() == e.full_counts().tolist() == count_monochromatic(col, ks).tolist()


def test_catalogue_contains_the_classic_spaces():
    names = [s.name for s in symmetric_catalogue(50)]
    assert "circ50" in names and "3xZ4xZ4+2" in names and "D25" in names
    assert "GF16/3" in [s.name for s in symmetric_catalogue(16)]
    assert any(cnt == 10 for _, cnt in multiplier_candidates(101, max_orbits=30, min_orbits=2))


# ------------------------------------------------------------------ local search
def test_local_search_bookkeeping_all_modes():
    cases = [([3, 5], 14, None), ([4, 4], 18, None), ([3, 3, 3], 17, None), ([4, 5], 22, None),
             ([2, 4], 9, None), ([3, 7], 21, None), ([6, 6], 30, None),
             ([4, 4], 19, 2), ([4, 5], 23, 3), ([3, 7], 22, 4), ([3, 3, 4], 25, 2)]
    for ks, n, m in cases:
        sp = full_space(n) if m is None else weak_space(n, m)
        for mode in (0, 1, 2, 3):
            e = Engine(n, ks, seed=7 + mode)
            e.set_space(sp)
            e.set_coloring(sp.coloring_from_x(RNG.integers(0, len(ks), sp.V)))
            r = e.search(maxit=2000, time_limit=2, mode=mode, nsample=(0 if mode == 0 else 40))
            assert e.check_bad() == 0
            assert e.counts().tolist() == count_monochromatic(e.coloring(), ks).tolist()
            assert sp.is_invariant(e.coloring()) and sp.is_invariant(e.best())
            assert abs(r.best - float(count_monochromatic(e.best(), ks).sum())) < 1e-9


def test_extension_space_keeps_base_frozen():
    base = solve([3, 5], 13, time=10, verbose=False).coloring
    sp = extension_space(base, 1)
    e = Engine(14, [3, 5], seed=3)
    e.set_space(sp)
    e.set_coloring(sp.coloring_from_x(RNG.integers(0, 2, sp.V)))
    e.search(maxit=500, time_limit=1)
    assert np.array_equal(e.best()[:13, :13], base)


def test_time_limit_zero_stops_immediately():
    e = Engine(30, [4, 5], seed=1)
    e.set_space(full_space(30))
    e.set_coloring(rand_col(30, 2))
    r = e.search(time_limit=0.0)
    assert r.iters <= 1 and r.seconds < 0.1


def test_interrupted_searches_keep_the_bookkeeping_exact():
    """With large k one clique count can outlast a time slice, so the kernels can be stopped
    in the middle of a step.  Whatever was interrupted, the counts, the list of bad edges and
    the best-so-far colouring must stay exact."""
    rng = np.random.default_rng(2024)
    cases = [(full_space(40), [3, 11]), (weak_space(41, 2), [3, 11]), (weak_space(40, 4), [4, 9]),
             (circulant_space(51), [3, 11]), (cayley_space(metacyclic_group(7, 3, 2), blocks=2), [3, 10])]
    idle = moved = 0
    for sp, ks in cases:
        e = Engine(sp.n, ks, seed=5)
        e.set_space(sp)
        for dense in (0.85, 0.8, 0.75, 0.7):    # mostly colour 1: many large cliques, slow counts
            if e.set_coloring(sp.coloring_from_x((rng.random(sp.V) < dense).astype(np.int8)), time_limit=0.3):
                break
        assert e.ready
        for t in range(40):
            limit = float(rng.choice([0.0, 1e-3, 1e-2, 5e-2, 0.15]))
            kw = {} if sp.sym else dict(mode=int(rng.integers(0, 4)), nsample=int(rng.choice([0, 40])))
            before = e.coloring()
            r = e.search(time_limit=limit, stall=5, kick=3, **kw)
            assert r.seconds < limit + 0.5
            idle += r.iters == 0
            moved += r.iters > 0
            if r.iters == 0:
                assert np.array_equal(before, e.coloring())
            assert sp.is_invariant(e.coloring()) and sp.is_invariant(e.best())
            truth = count_monochromatic(e.coloring(), ks, time_limit=10)
            assert truth is not None and e.counts().tolist() == truth.tolist()
            best = count_monochromatic(e.best(), ks, time_limit=10)
            assert best is not None and abs(r.best - float(best.sum())) < 1e-9
            if not sp.sym:
                assert e.check_bad() in (0, -1)     # -1: the list of bad edges is not complete yet
    assert idle > 20 and moved > 20, (idle, moved)


def test_counting_gives_up_in_time_on_hopeless_colourings():
    n, ks = 90, [3, 20]
    col = np.ones((n, n), dtype=np.int8)        # K_90 in colour 1: about 5e19 forbidden cliques
    np.fill_diagonal(col, -1)
    t0 = time.time()
    assert count_monochromatic(col, ks, time_limit=0.05) is None
    assert vertex_counts(col, ks, time_limit=0.05) is None
    e = Engine(n, ks)
    e.set_space(full_space(n))
    assert e.set_coloring(col, time_limit=0.05) is False
    assert time.time() - t0 < 3.0
    try:
        e.search(time_limit=0.1)
        raise AssertionError("searching without a loaded colouring must fail")
    except RuntimeError:
        pass
    assert e.set_coloring(rand_col(n, 2)) is True       # the engine is usable again
    r = e.search(time_limit=0.2)
    assert e.counts().tolist() == count_monochromatic(e.coloring(), ks).tolist() and r.iters > 0


# ------------------------------------------------------------------ complete orbit search
def _brute_sym_exists(sp, ks):
    for x in itertools.product(range(len(ks)), repeat=sp.V):
        if count_monochromatic(sp.coloring_from_x(np.array(x)), ks).sum() == 0:
            return True
    return False


def test_orbit_search_agrees_with_brute_force():
    """Every ordering option must give the brute-force verdict on symmetric spaces."""
    spaces = [circulant_space(n) for n in range(4, 17)] + [
        block_circulant_space(4, 2), block_circulant_space(3, 3, 1),
        cayley_space(abelian_group([2, 2, 2])), cayley_space(abelian_group([3, 3])),
        cayley_space(metacyclic_group(5, 2, 4)), cayley_space(abelian_group([2, 2]), blocks=2, fixed=1)]
    checked = empty = 0
    for sp in spaces:
        for ks in ([3, 3], [3, 4], [4, 4], [3, 5], [2, 4], [3, 3, 3], [3, 3, 4]):
            if len(ks) ** sp.V > 7000:
                continue
            truth = _brute_sym_exists(sp, ks)
            empty += not truth
            for caps, rnd, phase, act in itertools.product((False, True), repeat=4):
                ox = OrbitSearch(sp, ks, degree_caps=caps, randomise=rnd, phase=phase, activity=act, seed=5)
                st = ox.run(None)
                assert st in (OrbitSearch.FOUND, OrbitSearch.EXHAUSTED)
                assert (st == OrbitSearch.FOUND) == truth, (sp.name, ks, caps, rnd, phase, act)
                if truth:
                    col = ox.solution()
                    assert count_monochromatic(col, ks).sum() == 0 and sp.is_invariant(col)
                checked += 1
    assert checked > 1000 and empty > 20


def test_orbit_search_restart_keeps_completeness():
    sp = circulant_space(43)                       # no circulant (5,5) colouring on 43 vertices
    ox = OrbitSearch(sp, [5, 5], randomise=True, activity=True, seed=1)
    limit, restarts = 50, 0
    while ox.status == OrbitSearch.RUNNING:
        ox.run(None, max_nodes=max(1, limit - ox.run_nodes))
        if ox.status == OrbitSearch.RUNNING and ox.run_nodes >= limit:
            restarts += 1
            limit = limit * 2
            ox.restart(restarts)
    assert ox.status == OrbitSearch.EXHAUSTED and restarts >= 3


def test_trial_orbit_cliques_and_asymmetric_frozen_base():
    from ramsey_zero.spaces import Space, group_space
    # S4 on these vertices. Colouring its six edges at once creates a clique
    # whose interior and representative edge straddle several bitset words.
    vertices = [0, 64, 128, 129]
    cycle, swap = np.arange(130), np.arange(130)
    cycle[vertices] = vertices[1:] + vertices[:1]
    swap[vertices[:2]] = vertices[1::-1]
    sp = group_space(130, [cycle, swap])
    assert OrbitSearch(sp, [4, 2], degree_caps=False).status == OrbitSearch.EXHAUSTED

    # The second tied edge closes a triangle with frozen edges. The first cannot see it.
    base = np.ones((5, 5), np.int8)
    base[2, 4] = base[4, 2] = base[3, 4] = base[4, 3] = 0
    np.fill_diagonal(base, -1)
    sp = Space(5, [[(0, 1), (2, 3)]], False, base=base)
    ox = OrbitSearch(sp, [3, 7])
    assert ox.run(None) == OrbitSearch.FOUND
    assert np.array_equal(ox.solution(), base) and verify(ox.solution(), [3, 7])["valid"]


def test_orbit_search_reproduces_circulant_ramsey_numbers():
    """Published values RC(k,l): a circulant colouring exists on RC-1 vertices and on none of
    RC, RC+1, RC+2 (Harborth & Krause 2003; Coniglio et al. 2026)."""
    for (k, l), rc in known.CIRCULANT_RAMSEY.items():
        if rc > 66:
            continue                               # keep the test quick; larger ones pass too
        ox = OrbitSearch(circulant_space(rc - 1), [k, l])
        assert ox.run(60) == OrbitSearch.FOUND, (k, l, rc)
        assert verify(ox.solution(), [k, l])["valid"]
        for n in (rc, rc + 1, rc + 2):
            assert OrbitSearch(circulant_space(n), [k, l]).run(60) == OrbitSearch.EXHAUSTED, (k, l, n)
    # the irregular "first kind" values: no circulant on 15 / 25 / 37 vertices although larger ones exist
    for ks, n in (([3, 6], 15), ([3, 8], 25), ([3, 10], 37), ([4, 6], 32), ([5, 5], 39)):
        assert OrbitSearch(circulant_space(n), ks).run(60) == OrbitSearch.EXHAUSTED
        assert OrbitSearch(circulant_space(n + 1), ks).run(60) == OrbitSearch.FOUND


def test_orbit_search_extension_matches_brute_force():
    for ks, n0 in (([3, 4], 7), ([3, 5], 11), ([3, 5], 12), ([4, 4], 14), ([3, 3, 3], 10)):
        for seed in range(2):
            base = solve(ks, n0, time=20, verbose=False, seed=seed).coloring
            sp = extension_space(base, 1)
            truth = any(count_monochromatic(sp.coloring_from_x(np.array(x)), ks).sum() == 0
                        for x in itertools.product(range(len(ks)), repeat=n0))
            ox = OrbitSearch(sp, ks)
            st = ox.run(None)
            assert (st == OrbitSearch.FOUND) == truth
            if truth:
                assert np.array_equal(ox.solution()[:n0, :n0], base)
                assert count_monochromatic(ox.solution(), ks).sum() == 0
    bad = np.zeros((5, 5), np.int8)                # a base that already contains a triangle
    np.fill_diagonal(bad, -1)
    assert OrbitSearch(extension_space(bad, 1), [3, 3]).status == OrbitSearch.EXHAUSTED


def test_four_colour_record_space():
    """R(3,3,3,3) >= 51: the 3 x (Z4 x Z4) + 2 space holds a colouring; the Z16 version is empty."""
    sp = cayley_space(abelian_group([4, 4]), blocks=3, fixed=2)
    ox = OrbitSearch(sp, [3, 3, 3, 3], randomise=True, activity=True, seed=3)
    limit, restarts = 200, 0
    while ox.status == OrbitSearch.RUNNING and restarts < 60:
        ox.run(None, max_nodes=max(1, limit - ox.run_nodes))
        if ox.status == OrbitSearch.RUNNING:
            restarts += 1
            limit = int(limit * 1.5) + 1
            ox.restart(restarts)
    assert ox.status == OrbitSearch.FOUND and verify(ox.solution(), [3, 3, 3, 3])["valid"]
    assert OrbitSearch(cayley_space(cyclic_group(16), blocks=3, fixed=2), [3, 3, 3, 3]).run(30) == OrbitSearch.EXHAUSTED


# ------------------------------------------------------------------ proofs of impossibility
def test_recursive_upper_bounds():
    assert upper_bound([3, 3]) == 6 and upper_bound([3, 4]) == 9 and upper_bound([3, 5]) == 14
    assert upper_bound([4, 4]) == 18 and upper_bound([3, 3, 3]) == 17
    assert upper_bound([2, 7]) == 7 and upper_bound([5]) == 5
    # only an upper bound where the recursion is not tight (true values 18, 25, <=46)
    assert upper_bound([3, 6]) == 19 and upper_bound([4, 5]) == 31 and upper_bound([5, 5]) == 62


def test_order_limited_bounds_and_large_degree_caps():
    from ramsey_zero.exact import degree_bounds
    for ks in itertools.combinations_with_replacement(range(2, 6), 3):
        bound = upper_bound(ks)
        for n in {1, 8, 24, bound - 1, bound, bound + 1}:
            assert upper_bound(ks, max_n=n) == (bound if bound <= n else None)
            assert degree_bounds(ks, n) == [min(n - 1, d) for d in degree_bounds(ks)]
    ks = [20, 20]
    assert max(degree_bounds(ks)) > 2**31
    for search in (ExactSearch(ks, 12), OrbitSearch(circulant_space(12), ks)):
        assert search.run(None) == search.FOUND and verify(search.solution(), ks)["valid"]


def test_exact_budgets_and_terminal_results():
    ex = ExactSearch([3, 3], 5)
    assert ex.run(0) == ex.RUNNING and ex.nodes == 0
    for _ in range(100):
        before = ex.nodes
        ex.run(None, max_nodes=1)
        assert ex.nodes - before <= 1
        if ex.status != ex.RUNNING:
            break
    assert ex.status == ex.FOUND and verify(ex.solution(), [3, 3])["valid"]
    for n in (1, 5):
        res = solve([3, 3], n, routes=(), time=1, verbose=False)
        assert res.solved and res.route == "exact" and res.verification["valid"]
    sp = circulant_space(1)
    assert sp.V == 0 and OrbitSearch(sp, [3, 3]).status == OrbitSearch.FOUND
    ox = OrbitSearch(circulant_space(43), [5, 5])
    assert ox.run(None, max_nodes=10) == ox.RUNNING and ox.run_nodes == 10
    ox.restart(13)
    assert ox.nodes == 10 and ox.run_nodes == 0
    assert ox.run(None, max_nodes=1) == ox.RUNNING and ox.nodes == 11


def _brute_exists(ks, n):
    edges = [(u, v) for v in range(1, n) for u in range(v)]
    col = np.full((n, n), -1, np.int8)
    for assign in itertools.product(range(len(ks)), repeat=len(edges)):
        for (u, v), c in zip(edges, assign):
            col[u, v] = col[v, u] = c
        if count_monochromatic(col, ks).sum() == 0:
            return True
    return False


def test_exact_search_agrees_with_brute_force():
    """Both complete searches, with every combination of pruning rules, against brute force."""
    for ks in ([3, 3], [2, 3], [3, 4], [2, 2, 3], [2, 4], [3, 3, 2], [2, 2, 2]):
        for n in range(1, 8):
            if len(ks) ** (n * (n - 1) // 2) > 300_000:
                continue
            truth = _brute_exists(ks, n)
            for flags in range(8):
                ex = ExactSearch(ks, n, flags=flags)
                st = ex.run(30)
                assert st in (ExactSearch.FOUND, ExactSearch.IMPOSSIBLE)
                assert (st == ExactSearch.FOUND) == truth, (ks, n, flags)
                if st == ExactSearch.FOUND:
                    assert count_monochromatic(ex.solution(), ks).sum() == 0
            if n >= 2:
                for caps in (False, True):
                    ox = OrbitSearch(full_space(n), ks, degree_caps=caps)
                    assert (ox.run(30) == OrbitSearch.FOUND) == truth, (ks, n, caps)


def test_exact_search_known_values():
    for ks, R in (([3, 3], 6), ([3, 4], 9), ([3, 5], 14)):
        ex = ExactSearch(ks, R - 1)
        assert ex.run(60) == ExactSearch.FOUND and verify(ex.solution(), ks)["valid"]
        assert ExactSearch(ks, R).run(60) == ExactSearch.IMPOSSIBLE
        # the same verdict from pure search, without the degree-bound shortcut
        assert ExactSearch(ks, R, flags=3).run(120) == ExactSearch.IMPOSSIBLE


# ------------------------------------------------------------------ literature table
def test_known_table_is_consistent():
    for ks, lo in known.LOWER.items():
        up = known.UPPER.get(ks)
        assert lo >= max(ks), ks
        if up is not None:
            assert lo <= up, ks
        assert lo <= upper_bound(ks), ks           # the recursion is a valid upper bound
    for ks, up in known.UPPER.items():
        assert up <= upper_bound(ks), ks           # published bounds are at least as strong
    for (k, l), rc in known.CIRCULANT_RAMSEY.items():
        assert rc <= known.LOWER[(k, l)], (k, l)   # a circulant on rc-1 vertices gives R >= rc
    assert known.describe([3, 6], 18)[0] == "impossible" and known.describe([6, 3], 17)[0] == "known"
    assert known.describe([5, 5], 42)[0] == "known" and known.describe([5, 5], 43)[0] == "record"
    assert known.describe([5, 5], 46)[0] == "impossible" and known.describe([7, 30], 100)[0] == "unknown"
    assert known.describe([5, 7], 80)[0] == "record" and known.describe([3, 17], 92)[0] == "known"
    assert known.describe([3, 5, 5], 139)[0] == "known" and known.describe([3, 4, 8], 193)[0] == "record"
    assert known.describe([3, 18], 100)[0] == "known" and known.describe([3, 18], 101)[0] == "record"


# ------------------------------------------------------------------ the solver
def test_solver_proves_or_reports_impossible_targets():
    res = solve([3, 3], 6, time=99999999, verbose=False)   # used to run forever
    assert res.impossible and not res.solved and res.seconds < 5
    res = solve([3, 3, 3], 17, time=99999999, verbose=False)
    assert res.impossible and res.seconds < 5
    res = solve([3, 6], 18, time=99999999, verbose=False)  # not provable here, but published
    assert res.known_impossible and not res.impossible and res.seconds < 5 and res.status == "known impossible"
    res = solve([3, 6], 18, time=1.5, verbose=False, known="warn")
    assert not res.solved and not res.known_impossible and res.status == "unsolved"


def test_known_values_are_found_and_verified():
    for ks, n in (([3, 5], 13), ([3, 6], 17), ([3, 7], 22), ([4, 4], 17), ([3, 3, 3], 16), ([4, 5], 24),
                  ([3, 9], 35), ([3, 3, 4], 29), ([5, 5], 42), ([6, 6], 101)):
        res = solve(ks, n, time=180, verbose=False, seed=0)
        assert res.solved, (ks, n)
        v = verify(res.coloring, ks)
        assert v["valid"] and all(w < k for w, k in zip(v["clique_numbers"], ks))
        assert not res.record                      # all of these are known sizes


def test_parallel_workers():
    res = solve([5, 5], 42, time=120, verbose=False, jobs=2)
    assert res.solved and verify(res.coloring, [5, 5])["valid"]
    assert solve([3, 3], 6, time=60, verbose=False, jobs=2).impossible
    res = solve([4, 6], 36, time=3, verbose=False, jobs=2)      # open problem: must stop on time
    assert not res.solved and res.seconds < 15


def test_init_and_best_near_solution():
    res = solve([4, 6], 35, time=3, verbose=False, routes=("full",))
    assert not res.solved and res.best_coloring is not None and res.best_coloring.shape == (35, 35)
    good = solve([4, 5], 24, time=30, verbose=False).coloring
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "c.txt")
        save_coloring(path, good, [4, 5])
        again = solve([4, 5], 24, time=30, verbose=False, init=path)
    assert again.solved and again.route == "init"


def test_resuming_one_vertex_extensions():
    from unittest.mock import patch
    rz = RamseyZero([3, 3], 5, Config(routes=("ascend",), verbose=False))
    base = circulant_space(5).coloring_from_x([0, 1])[:-1, :-1]
    run = OrbitSearch.run
    # Deterministic short slices: no individual call can assign all four new edges.
    with patch.object(OrbitSearch, "run", lambda ox, time_limit, max_nodes=0: run(ox, time_limit, 1)):
        assert rz.extend_exact(base, 0) is None
        for _ in range(32):
            col = rz.extend_exact(base.copy(), 1)
            if col is not None:
                break
    assert col is not None and np.array_equal(col[:-1, :-1], base) and verify(col, [3, 3])["valid"]


def test_initial_colouring_list_and_saved_score():
    good = circulant_space(5).coloring_from_x([0, 1])
    bad = np.zeros_like(good)
    np.fill_diagonal(bad, -1)
    opts = dict(exact=False, routes=(), time=1, verbose=False)
    for start in ([bad, good], good.tolist()):
        res = solve([3, 3], 5, init=start, **opts)
        assert res.solved and res.route == "init" and np.array_equal(res.coloring, good)
    res = solve([3, 3], 5, init=bad, **opts)
    assert np.array_equal(res.best_coloring, bad) and res.best_score == 10
    assert not solve([3, 3], 5, init=good + 0.25, **opts).solved


def test_graph6_and_smaller_starting_colourings():
    from ramsey_zero.verify import coloring_from_graph, from_graph6, graph_of, load_colorings, to_graph6
    for n in (1, 2, 7, 30, 63, 64, 100):
        adj = (RNG.random((n, n)) < 0.5).astype(np.int8)
        adj = np.triu(adj, 1)
        adj = adj + adj.T
        assert np.array_equal(from_graph6(to_graph6(adj)), adj)
    base = solve([4, 5], 23, time=30, verbose=False, seed=3).coloring
    with tempfile.TemporaryDirectory() as d:
        g6 = os.path.join(d, "r45_23.g6")
        with open(g6, "w") as f:                # a graph6 file with two graphs
            f.write(">>graph6<<" + to_graph6(graph_of(base, 0)) + "\n" + to_graph6(graph_of(base, 0)) + "\n")
        cols = load_colorings(g6)
        assert len(cols) == 2 and np.array_equal(cols[0], coloring_from_graph(graph_of(base, 0)))
        assert verify(cols[0], [4, 5])["valid"]
        res = solve([4, 5], 24, time=60, verbose=False, init=g6, routes=("ascend",), exact=False)
    assert res.solved and res.route == "ascend" and verify(res.coloring, [4, 5])["valid"]


def test_loader_reads_witness_formats():
    """Formats used by other projects: gzip, colour matrices numbered from 1 with 0 on the
    diagonal (Exoo, ramsey-witnesses), and numpy-printed 0/1 matrices (AlphaEvolve)."""
    import gzip
    from ramsey_zero.verify import graph_of, load_coloring, load_colorings, to_graph6
    col = solve([3, 3, 4], 29, time=30, verbose=False, seed=2).coloring
    n = col.shape[0]
    with tempfile.TemporaryDirectory() as d:
        cm = os.path.join(d, "x.colormat.gz")       # colours 1..3, 0 on the diagonal
        with gzip.open(cm, "wt") as f:
            for i in range(n):
                f.write("".join("0" if i == j else str(int(col[i, j]) + 1) for j in range(n)) + "\n")
        assert np.array_equal(load_colorings(cm)[0], col) and np.array_equal(load_coloring(cm)[0], col)
        two = solve([4, 5], 24, time=30, verbose=False, seed=4).coloring
        A = graph_of(two, 0)
        npm = os.path.join(d, "R(4, 5) >= 25.txt")   # numpy-printed adjacency matrix
        with open(npm, "w") as f:
            f.write("[" + "\n ".join("[" + " ".join(str(int(v)) for v in row) + "]" for row in A) + "]\n")
        g6 = os.path.join(d, "x.g6.gz")
        with gzip.open(g6, "wt") as f:
            f.write(">>graph6<<\n" + to_graph6(A) + "\n")
        for path in (npm, g6):
            got = load_colorings(path)[0]
            assert np.array_equal(graph_of(got, 0), A) and verify(got, [4, 5])["valid"]


def test_compare_finds_relabelled_and_complemented_copies():
    try:
        import networkx  # noqa: F401
    except ImportError:
        return                                  # optional dependency
    from ramsey_zero.__main__ import main
    from ramsey_zero.verify import graph_of, to_graph6
    col = solve([4, 5], 24, time=30, verbose=False, seed=1).coloring
    A = graph_of(col, 0)
    p = RNG.permutation(24)
    with tempfile.TemporaryDirectory() as d:
        cert = os.path.join(d, "c.txt")
        save_coloring(cert, col, [4, 5])
        for name, g, word in (("same", A[np.ix_(p, p)], "KNOWN"),
                              ("comp", (1 - A - np.eye(24, dtype=A.dtype))[np.ix_(p, p)], "KNOWN"),
                              ("diff", np.where(np.arange(24)[:, None] + np.arange(24) == 1, 1 - A, A), "NEW")):
            g6 = os.path.join(d, name + ".g6")
            with open(g6, "w") as f:
                f.write(to_graph6(g) + "\n")
            import contextlib, io
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                main(["compare", cert, g6])
            assert buf.getvalue().startswith(word), (name, buf.getvalue())


def test_time_limit_is_kept_on_large_instances():
    # large k: single clique counts used to overrun the limit by tens of seconds
    for ks, n, limit in (([3, 19], 105, 4.0), ([6, 8], 120, 3.0)):
        t0 = time.time()
        res = solve(ks, n, time=limit, verbose=False, known="warn")
        assert time.time() - t0 < limit + 6.0, (ks, n, time.time() - t0)
        assert res.solved or res.best_score > 0


def test_overrunning_arms_pay_the_time_back():
    rz = RamseyZero([4, 5], 24, Config(time=1000, verbose=False))
    for i in range(len(rz.arms)):
        rz.bandit.update(i, 0.5)
    rz.t0 = time.time()
    rz.arms[0].debt = 2.0                       # ran 2 s over; slices are 0.1 s
    picks = []
    for _ in range(40 * len(rz.arms)):
        i = rz._pick_local(0.1)
        if i is not None:
            rz.bandit.update(i, 0.5)
            picks.append(i)
    first = picks.index(0)
    assert first >= 2 * (len(rz.arms) - 1)      # the others ran at least twice each meanwhile
    assert rz.arms[0].debt <= 0 and picks.count(0) < picks.count(1)
    rz.arms[1].last = 1e9                       # an arm that could not finish in the time left
    assert all(rz._pick_local(0.1) != 1 for _ in range(50))


def test_verifier_rejects_bad_colourings():
    col = rand_col(20, 2)  # random 2-colouring of K_20 certainly contains a mono K_4
    assert not verify(col, [4, 4])["valid"]
    assert verify(np.full((6, 6), 0.5), [3, 3])["valid"] is False
    assert verify(np.zeros((3, 2)), [3, 3])["valid"] is False
    for ks in ([], [3, float("nan")], [3, -1]):
        assert verify(col, ks)["valid"] is False
    assert verify(col, [4, 4], time_limit=0)["valid"] is None
    result = verify(np.zeros((20, 20)), [3, 3])
    assert result["valid"] is False and len(result["witness_cliques"][0]) == 3


def test_native_matrix_inputs():
    from ramsey_zero.core import find_clique
    from ramsey_zero.spaces import Space
    from ramsey_zero.verify import from_graph6, to_graph6
    weighted = np.array([[0, 0.5, 256], [0.5, 0, -1], [256, -1, 0]])
    assert find_clique(weighted, 3) == [0, 1, 2]
    with np.testing.assert_raises(ValueError):
        find_clique(weighted, 2, cand=[True])
    with np.testing.assert_raises(ValueError):
        count_monochromatic(weighted, [3, 3])
    with np.testing.assert_raises(ValueError):
        from_graph6(to_graph6(weighted) + "?")
    for fn in (count_monochromatic, vertex_counts):
        with np.testing.assert_raises(ValueError):
            fn(np.zeros((4, 2)), [3, 3])
    e = Engine(4, [3, 3])
    e.set_space(full_space(4))
    with np.testing.assert_raises(ValueError):
        e.set_coloring(np.zeros((3, 3)))
    assert e.set_coloring(np.zeros((4, 4), dtype=int))
    with np.testing.assert_raises(ValueError):
        e.set_weights([1.0])
    with np.testing.assert_raises(ValueError):
        e.set_space(Space(4, [[(0, 1)], [(1, 0)]], False))
    assert e.ready and e.search(maxit=0).best == 4
    e.set_space(circulant_space(4))
    with np.testing.assert_raises(RuntimeError):
        e.search(maxit=0)


def test_policy_alignment_recovers_symmetric_copy():
    sp = circulant_space(31)
    pol = OrbitPolicy(sp.V, 2, rng=np.random.default_rng(0))
    target = np.random.default_rng(1).integers(0, 2, sp.V).astype(np.int8)
    pol.p = np.where(target[:, None] == np.arange(2)[None, :], 0.9, 0.1)
    perms = sp.orbit_perms()
    g = perms[5]
    image = np.empty_like(target)
    image[g] = target                 # an isomorphic copy in another "gauge"
    back = pol.align(image, perms, color_permutations([4, 4]))
    assert pol.loglik(back) >= pol.loglik(target) - 1e-9


def test_find_clique_matches_brute_force():
    from ramsey_zero.core import find_clique, find_independent_set
    from ramsey_zero.surgery import circulant_graph
    rng = np.random.default_rng(3)

    def omega(a, vs):
        for r in range(len(vs), 0, -1):
            if any(all(a[x, y] for x, y in itertools.combinations(S, 2)) for S in itertools.combinations(vs, r)):
                return r
        return 0

    for _ in range(150):
        n = int(rng.integers(1, 12))
        a = (rng.random((n, n)) < rng.random()).astype(np.int8)
        a = np.triu(a, 1)
        a = a + a.T
        cand = rng.random(n) < 0.75
        for mask in (None, cand):
            vs = [v for v in range(n) if mask is None or mask[v]]
            w = omega(a, vs)
            for j in range(w + 2):
                r = find_clique(a, j, mask)
                if j <= w:
                    assert isinstance(r, list) and len(r) == j and set(r) <= set(vs)
                    assert all(a[x, y] for x, y in itertools.combinations(r, 2))
                else:
                    assert r is None
    paley17 = circulant_graph(17, (1, 2, 4, 8))       # (4,4)-graph: independence number 3
    assert len(find_independent_set(paley17, 3)) == 3 and find_independent_set(paley17, 4) is None
    big = np.zeros((300, 300), dtype=np.int8)          # several bitset words: a K6 at the end only
    big[-6:, -6:] = 1
    np.fill_diagonal(big, 0)
    assert find_clique(big, 6) == list(range(294, 300)) and find_clique(big, 7) is None


def _apply_surgery(G, res):
    """Rebuild the graph from the change that a SurgeryResult reports."""
    n = G.shape[0]
    A = np.pad(G, ((0, 1), (0, 1))) if res.new_neighbours is not None else G.copy()
    for u, w in res.added:
        A[u, w] = A[w, u] = 1
    for u, w in res.removed:
        A[u, w] = A[w, u] = 0
    if res.new_neighbours is not None:
        A[n, res.new_neighbours] = A[res.new_neighbours, n] = 1
    keep = [v for v in range(A.shape[0]) if v not in set(res.deleted)]
    return A[np.ix_(keep, keep)]


def test_surgery_finds_and_proves():
    try:
        import pysat  # noqa: F401
    except ImportError:
        print("  (skipped: pip install python-sat)")
        return
    from ramsey_zero.surgery import Surgery, circulant_graph, parse_vertices
    quiet = dict(log=lambda *m: None)

    def check(res, k, n):
        assert res.status == "found" and res.adjacency.shape == (n, n)
        col = np.where(res.adjacency == 1, 0, 1).astype(np.int8)
        np.fill_diagonal(col, -1)
        assert count_monochromatic(col, [3, k]).sum() == 0 and verify(col, [3, k])["valid"]

    G = circulant_graph(21, (1, 3, 8))                 # a (3,7)-graph on 21 vertices
    res = Surgery(G, 6, range(21), range(21), 5, **quiet).run(60)
    check(res, 6, 16)                                  # a (3,6)-graph on 16: 5 deletions, rewired
    assert len(res.deleted) == 5 and np.array_equal(_apply_surgery(G, res), res.adjacency)
    G = circulant_graph(16, (1, 3, 8))                 # a (3,6)-graph on 16 vertices
    res = Surgery(G, 5, range(16), range(16), 4, new_vertex=True, **quiet).run(60)
    check(res, 5, 13)                                  # 4 deletions and one new vertex
    assert res.new_neighbours is not None and np.array_equal(_apply_surgery(G, res), res.adjacency)
    even = parse_vertices("mod 2=0", 16)               # rewiring the even vertices is not enough
    assert Surgery(G, 5, even, even, 3, **quiet).run(60).status == "unsat"
    assert Surgery(G, 6, [], [], 0, **quiet).run(10).status == "found"   # nothing to change: already valid


def test_vertex_specs():
    from ramsey_zero.surgery import is_circulant, load_source, parse_vertices
    assert parse_vertices("mod 5=0", 20) == [0, 5, 10, 15]
    assert parse_vertices("mod 6 = 1, 4", 13) == [1, 4, 7, 10]
    assert parse_vertices("0-10:5,12", 20) == [0, 5, 10, 12]
    assert parse_vertices("all", 3) == [0, 1, 2] and parse_vertices("", 3) == []
    assert parse_vertices("ap 7:5", 20) == [0, 1, 7, 8, 14] and parse_vertices("ap 3:4@2", 10) == [1, 2, 5, 8]
    G, _ = load_source("circulant 13:1,5")
    assert G.shape == (13, 13) and G.sum() == 13 * 4 and is_circulant(G)


def test_symmetry_reduced_alpha_proofs():
    """certificates/alpha_proofs.py agrees with plain complete search (circulants and dihedral Cayley graphs)."""
    sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "certificates"))
    import alpha_proofs as ap
    from ramsey_zero.core import find_independent_set
    rng = np.random.default_rng(4)

    def alpha(A):
        a = 1
        while find_independent_set(A, a + 1) is not None:
            a += 1
        return a

    for _ in range(25):                                    # circulants: translation and reflection generate
        n = int(rng.integers(12, 45))
        S = set()
        for d in rng.choice(np.arange(1, n // 2 + 1), size=int(rng.integers(1, max(2, n // 8))), replace=False):
            S |= {int(d), n - int(d)}
        A = ap.circulant_graph(n, S)
        gens = [[(x + 1) % n for x in range(n)], [(-x) % n for x in range(n)]]
        a = alpha(A)
        for k in (a, a + 1):
            if k >= 3:
                want = "FOUND" if k <= a else "PROVED"
                assert ap.circulant(n, sorted(S), k) == want and ap.vertex_transitive(A, k, gens) == want
    for m in (5, 7, 9, 12):                                # dihedral group: vertex r + m f, left multiplication
        mul = lambda a, b: ((a[0] + (b[0] if a[1] == 0 else -b[0])) % m, (a[1] + b[1]) % 2)
        el = [(r, f) for f in (0, 1) for r in range(m)]
        idx = {e: i for i, e in enumerate(el)}
        gens = [[idx[mul(g, e)] for e in el] for g in ((1, 0), (0, 1))]
        for _ in range(6):
            S = set()
            for i in rng.choice(np.arange(1, 2 * m), size=int(rng.integers(1, 4)), replace=False):
                s = el[int(i)]
                S |= {s, ((-s[0]) % m, 0) if s[1] == 0 else s}
            A = np.zeros((2 * m, 2 * m), dtype=np.int8)
            for x in el:
                for s in S:
                    A[idx[x], idx[mul(x, s)]] = 1
            a = alpha(A)
            for k in (a, a + 1):
                if k >= 3:
                    assert ap.vertex_transitive(A, k, gens) == ("FOUND" if k <= a else "PROVED")


if __name__ == "__main__":
    import time
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            t = time.time()
            fn()
            print(f"ok {name}  ({time.time() - t:.1f}s)", flush=True)
