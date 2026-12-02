"""Surgery: delete vertices from a (3,k+1)-graph and rewire part of it into a (3,k)-graph.

This is how the witnesses for R(3,23) >= 140 and >= 141 were made: start from the 150-vertex
circulant (3,24)-graph of Coniglio et al. (distances 5,15,18,24,25,26,32,60,68,70,74), delete
ten or eleven vertices of the residue class 0 mod 5, and rewire the edges inside what is left
of that class.

The problem.  G is a triangle-free graph on N vertices.  Choose
  * a FREE set C: every pair inside C may become an edge or a non-edge;
  * a POOL P: the vertices that may be deleted; exactly h of them are deleted;
  * optionally ONE NEW vertex, whose pairs to all other vertices are free.
Every other pair keeps its status in G.  Wanted: a triangle-free graph with no independent
k-set on N - h (+ 1) vertices, i.e. a witness for R(3,k) > N - h (+ 1).

The method (counterexample-guided SAT).  Variables: d_v (v in P is deleted), x_p (pair p inside
C is an edge), y_v (the new vertex is joined to v).  Fixed clauses: exactly h deletions, and no
triangle: an edge inside C needs every common neighbour outside C deleted (a pair with such a
neighbour outside the pool never becomes an edge), three free pairs never form a triangle, and
the new vertex's neighbours are pairwise non-adjacent.  A SAT solver proposes an assignment,
and RamseyZero's C branch and bound looks for an independent k-set in the resulting graph.
Each one found becomes a clause -- delete one of its vertices, or turn one of its free pairs
into an edge -- after it is shrunk to fewer free vertices where an independent set of the
untouched part (outside C and P) still completes it.  The search is complete: it ends with a
graph (checked again from scratch), with a proof that this choice of C, P and h admits none
(UNSAT), or at the time limit (undecided).

Needs the python-sat package (pip install python-sat).
"""
from __future__ import annotations

import itertools
import time
from dataclasses import dataclass, field

import numpy as np

from .core import TIMEOUT, find_independent_set


def _solver(clauses):
    try:
        from pysat.solvers import Cadical153 as S
    except ImportError:
        try:
            from pysat.solvers import Glucose4 as S
        except ImportError as e:
            raise ImportError("the surgery command needs the python-sat package: pip install python-sat") from e
    return S(bootstrap_with=clauses)


def _card_equals(lits, bound, top):
    try:
        from pysat.card import CardEnc, EncType
    except ImportError as e:
        raise ImportError("the surgery command needs the python-sat package: pip install python-sat") from e
    if not lits:
        return ([] if bound == 0 else [[]]), top
    enc = CardEnc.equals(lits=lits, bound=bound, top_id=top, encoding=EncType.seqcounter)
    return enc.clauses, max(top, enc.nv)


@dataclass
class SurgeryResult:
    status: str                       # "found", "unsat" or "undecided"
    adjacency: np.ndarray = None      # the new graph (found), or an unproven candidate (undecided)
    labels: list = None               # original label of each vertex of `adjacency`; N = the new vertex
    deleted: list = field(default_factory=list)
    added: list = field(default_factory=list)      # pairs inside C that became edges (original labels)
    removed: list = field(default_factory=list)    # edges inside C that were removed
    new_neighbours: list = None                    # neighbours of the new vertex (original labels)
    blocking_set: list = None         # unsat: an independent k-set that no allowed change can touch
    iterations: int = 0
    clauses: int = 0
    seconds: float = 0.0
    note: str = ""

    def construction(self, source=""):
        """The change as text, in the source graph's labels."""
        parts = [f"Start from {source}" if source else "Start from the source graph"]
        if self.deleted:
            parts.append(f"delete vertices {','.join(map(str, self.deleted))}")
        if self.removed:
            parts.append("delete edges " + ",".join(f"({u},{w})" for u, w in self.removed))
        if self.added:
            parts.append("add edges " + ",".join(f"({u},{w})" for u, w in self.added))
        if self.new_neighbours is not None:
            nn = max(self.labels)
            parts.append(f"add a vertex labelled {nn} joined to {','.join(map(str, self.new_neighbours))}")
        return "; ".join(parts) + "; vertices keep their labels in ascending order (graph6 positions follow it)."


class Surgery:
    """One surgery problem.  adj: 0/1 adjacency of a triangle-free graph (the colour-0 graph of a
    (3,k+1)-colouring); k: forbidden independent set size of the target; free, pool: vertex
    lists; h: number of deletions; new_vertex: add one vertex with free pairs."""

    def __init__(self, adj, k, free, pool, h, new_vertex=False, seed=0, log=print):
        adj = np.array(adj, dtype=np.int8)
        n = adj.shape[0]
        if adj.shape != (n, n) or not (adj == adj.T).all() or adj.diagonal().any():
            raise ValueError("adjacency matrix must be symmetric with a zero diagonal")
        if np.trace(adj.astype(np.int64) @ adj @ adj):
            raise ValueError("the source graph has a triangle: surgery needs a triangle-free graph")
        self.N, self.k, self.log = n, int(k), log
        self.C = sorted(set(int(v) for v in free))
        self.P = sorted(set(int(v) for v in pool))
        if any(not 0 <= v < n for v in self.C + self.P):
            raise ValueError("free or pool vertex out of range")
        if not 0 <= h <= len(self.P):
            raise ValueError(f"cannot delete {h} vertices from a pool of {len(self.P)}")
        self.h, self.new = int(h), bool(new_vertex)
        self.inC = np.zeros(n, bool)
        self.inC[self.C] = True
        self.inP = np.zeros(n, bool)
        self.inP[self.P] = True
        self.G = adj
        H = adj.copy()
        H[np.ix_(self.C, self.C)] = 0              # pairs inside C are decided by the solver
        self.H = H
        rng = np.random.default_rng(seed)
        self.top = 0

        def var():
            self.top += 1
            return self.top

        self.d = {}
        for v in rng.permutation(self.P):
            self.d[int(v)] = var()
        self.x, req = {}, {}
        pairs = list(itertools.combinations(self.C, 2))
        for i in rng.permutation(len(pairs)):
            u, w = pairs[i]
            common = np.nonzero(H[u] & H[w])[0]        # common neighbours, all outside C
            if any(not self.inP[c] for c in common):
                continue                                # this pair can never become an edge
            self.x[(u, w)] = var()
            req[(u, w)] = [int(c) for c in common]
        self.y = {}
        if self.new:
            for v in rng.permutation(n):
                self.y[int(v)] = var()
        clauses, self.top = _card_equals(list(self.d.values()), self.h, self.top)
        for p, v in self.x.items():
            for c in req[p]:
                clauses.append([-v, self.d[c]])
        tri = 0
        for u, w, z in itertools.combinations(self.C, 3):
            a, b, c = self.x.get((u, w)), self.x.get((w, z)), self.x.get((u, z))
            if a and b and c:
                clauses.append([-a, -b, -c])
                tri += 1
        if self.new:
            for u, w in zip(*np.nonzero(np.triu(H, 1))):
                clauses.append([-self.y[int(u)], -self.y[int(w)]])
            for (u, w), v in self.x.items():
                clauses.append([-self.y[u], -self.y[w], -v])
        self.base = clauses
        self.out_untouched = np.array([not self.inC[v] and not self.inP[v] for v in range(n)])
        self._cache = {}
        self.info = dict(free=len(self.C), pool=len(self.P), deletions=self.h,
                         candidate_pairs=len(self.x), of_pairs=len(pairs), new_vertex=self.new)

    # ------------------------------------------------------------------ helpers
    def _graph(self, model):
        n = self.N
        dele = sorted(v for v, var in self.d.items() if var in model)
        G = self.H.copy()
        for (u, w), var in self.x.items():
            if var in model:
                G[u, w] = G[w, u] = 1
        gone = set(dele)
        labels = [v for v in range(n) if v not in gone]
        if self.new:
            G = np.pad(G, ((0, 1), (0, 1)))
            for v, var in self.y.items():
                if var in model:
                    G[n, v] = G[v, n] = 1
            labels.append(n)
        return np.ascontiguousarray(G[np.ix_(labels, labels)]), labels, dele

    def _clause(self, I):
        """Clause for an independent k-set I (original labels; N = new vertex)."""
        n = self.N
        S = [v for v in I if v != n]
        lits = [self.d[v] for v in S if v in self.d]
        free = sorted(v for v in S if self.inC[v])
        lits += [self.x[p] for p in itertools.combinations(free, 2) if p in self.x]
        if n in I:
            lits += [self.y[v] for v in S]
        return lits

    def _completes(self, S, budget):
        """Does an independent set of the untouched part, adjacent to no vertex of S, have
        k - |S| vertices?  Independent of the solver's choices, so it is cached (an undecided
        check counts as no)."""
        key = tuple(S)
        r = self._cache.get(key)
        if r is None:
            cand = self.out_untouched.copy()
            for x in S:
                cand &= self.H[x] == 0
            r = isinstance(find_independent_set(self.H, self.k - len(S), cand, time_limit=budget), list)
            self._cache[key] = r
        return r

    def _shrink(self, I, budget):
        """A smaller clause: free vertices S of I that an independent set of the untouched part
        (outside C and P, adjacent to no vertex of S) completes to k vertices."""
        if self.N in I:
            return self._clause(I)
        S = sorted(v for v in I if self.inC[v])
        J = [v for v in I if not self.inC[v]]
        if any(self.inP[v] for v in J) and not self._completes(S, budget):
            return self._clause(I)                 # the rest of I can be deleted: keep it whole
        for v in list(S):
            S2 = [x for x in S if x != v]
            if self._completes(S2, budget):
                S = S2
        lits = [self.d[v] for v in S if v in self.d]
        lits += [self.x[p] for p in itertools.combinations(S, 2) if p in self.x]
        return lits

    def _result(self, status, model=None, adj=None, labels=None, dele=None, **kw):
        res = SurgeryResult(status, **kw)
        if model is not None:
            res.adjacency, res.labels, res.deleted = adj, labels, dele
            gone = set(dele)
            for (u, w) in itertools.combinations(self.C, 2):
                if u in gone or w in gone:
                    continue
                on = (u, w) in self.x and self.x[(u, w)] in model
                if on and not self.G[u, w]:
                    res.added.append((u, w))
                elif self.G[u, w] and not on:
                    res.removed.append((u, w))
            if self.new:
                res.new_neighbours = sorted(v for v, var in self.y.items() if var in model and v not in gone)
        return res

    # ------------------------------------------------------------------ main loop
    def run(self, seconds=600.0, check_time=20.0, shrink_time=0.25, heartbeat=30.0):
        t0 = time.time()
        k, info = self.k, self.info
        self.log(f"  free {info['free']} vertices ({info['candidate_pairs']} of {info['of_pairs']} pairs can "
                 f"become edges), pool {info['pool']}, delete {info['deletions']}"
                 + (", plus a new vertex" if self.new else ""))
        # an independent k-set among vertices that nothing touches can never be destroyed
        r = find_independent_set(self.H, k, self.out_untouched, time_limit=check_time)
        if isinstance(r, list):
            return self._result("unsat", blocking_set=r, seconds=time.time() - t0,
                                note="an independent set avoids the free set and the pool")
        sat = _solver(self.base)
        hint = [v if self.G[p] else -v for p, v in self.x.items()]   # start near the source graph
        hint += [-v for v in self.y.values()]
        try:
            sat.set_phases(hint)
        except Exception:  # noqa: BLE001 -- older python-sat: no phases, only slower
            pass
        it = ncl = 0
        sizes = []
        next_log = t0 + heartbeat
        try:
            while True:
                left = seconds - (time.time() - t0)
                if left <= 0:
                    return self._result("undecided", iterations=it, clauses=ncl, seconds=time.time() - t0)
                if not sat.solve():
                    return self._result("unsat", iterations=it, clauses=ncl, seconds=time.time() - t0,
                                        note="no choice of deletions and edges is left")
                model = set(l for l in sat.get_model() if l > 0)
                adj, labels, dele = self._graph(model)
                it += 1
                I = find_independent_set(adj, k, time_limit=min(check_time, left))
                if I is TIMEOUT:
                    self.log(f"  iteration {it}: no independent {k}-set found in {min(check_time, left):.0f}s; "
                             f"proving that there is none ...")
                    left = seconds - (time.time() - t0)
                    I = find_independent_set(adj, k, time_limit=max(left, 0.0))
                    if I is TIMEOUT:
                        return self._result("undecided", model, adj, labels, dele, iterations=it, clauses=ncl,
                                            seconds=time.time() - t0,
                                            note="time ran out while proving a candidate: check it with verify")
                if I is None:
                    return self._result("found", model, adj, labels, dele, iterations=it, clauses=ncl,
                                        seconds=time.time() - t0)
                orig = [labels[i] for i in I]
                lits = self._shrink(orig, shrink_time)
                if not lits:
                    return self._result("unsat", iterations=it, clauses=ncl, seconds=time.time() - t0,
                                        blocking_set=sorted(orig),
                                        note="an independent set that no allowed change can touch")
                sat.add_clause(lits)
                ncl += 1
                sizes.append(len(lits))
                if time.time() >= next_log:
                    next_log = time.time() + heartbeat
                    self.log(f"  {it} candidates rejected, last clause {len(lits)} literals "
                             f"(mean {np.mean(sizes[-100:]):.1f}), {time.time() - t0:.0f}s")
        finally:
            sat.delete()


# ---------------------------------------------------------------------- inputs
def parse_vertices(spec, n):
    """Vertex set from text: 'all', 'mod M=R' or 'mod M=R1,R2', 'ap S:L' (L terms of the
    progression 0, S, 2S, ... mod n; 'ap S:L@A' starts at A), or a list like '0,5,10-20,30-60:5'
    (a-b inclusive, a-b:s every s-th)."""
    s = str(spec).strip().lower()
    if s in ("", "none"):
        return []
    if s == "all":
        return list(range(n))
    if s.startswith("ap"):
        body = s[2:].replace(" ", "")
        body, _, a_s = body.partition("@")
        st_s, _, l_s = body.partition(":")
        step, length, start = int(st_s), int(l_s), int(a_s or 0)
        out = [(start + i * step) % n for i in range(length)]
        if len(set(out)) != len(out):
            raise ValueError(f"{spec!r}: the progression repeats a vertex mod {n}")
        return sorted(out)
    if s.startswith("mod"):
        body = s[3:].replace(" ", "")
        m_s, _, r_s = body.partition("=")
        m = int(m_s)
        rs = {int(x) % m for x in r_s.split(",") if x != ""}
        if m < 1 or not rs:
            raise ValueError(f"bad class specification {spec!r}: use e.g. 'mod 5=0'")
        return [v for v in range(n) if v % m in rs]
    out = set()
    for item in s.replace(" ", "").split(","):
        if not item:
            continue
        step = 1
        if ":" in item:
            item, st = item.split(":")
            step = int(st)
        if "-" in item:
            a, b = item.split("-", 1)
            out.update(range(int(a), int(b) + 1, step))
        else:
            out.add(int(item))
    bad = [v for v in out if not 0 <= v < n]
    if bad:
        raise ValueError(f"vertices out of range 0..{n - 1}: {sorted(bad)[:5]}")
    return sorted(out)


def circulant_graph(n, dists):
    a = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for d in dists:
            d %= n
            if d:
                a[i, (i + d) % n] = a[(i + d) % n, i] = 1
    return a


def is_circulant(adj):
    n = adj.shape[0]
    row = adj[0]
    return all(np.array_equal(adj[i], np.roll(row, i)) for i in range(n))


def load_source(spec):
    """Graph from 'circulant N:d1,d2,...' or a file (certificate, matrix, graph6): the
    triangle-free colour class.  Returns (adjacency, description)."""
    s = str(spec).strip()
    if s.lower().startswith("circulant"):
        body = s[len("circulant"):].strip()
        n_s, _, d_s = body.partition(":")
        n = int(n_s)
        dists = [int(x) for x in d_s.replace(" ", "").split(",") if x]
        return circulant_graph(n, dists), f"the circulant graph on Z_{n} with distances {','.join(map(str, dists))}"
    from .verify import load_coloring
    col, _ = load_coloring(s)
    col = np.asarray(col)
    for c in sorted(set(np.unique(col).tolist()) - {-1}):
        a = (col == c).astype(np.int8)
        np.fill_diagonal(a, 0)
        if not np.trace(a.astype(np.int64) @ a @ a):
            return a, f"{s} (colour {c})"
    raise ValueError(f"{s}: no colour class is triangle-free")


def ap_scan_steps(n):
    """Steps s = 1 .. n/2: the progressions 0, s, 2s, ... (s and -s give the same set)."""
    return list(range(1, n // 2 + 1))


def class_scan_cases(n, h, max_size=75):
    """Free set = pool = one residue class mod m, for every divisor m of n whose class is big
    enough for the deletions and small enough for the solver."""
    cases = []
    for m in range(2, n):
        if n % m:
            continue
        size = n // m
        if size < h + 2 or size > max_size:
            continue
        cases.append(m)
    return cases
