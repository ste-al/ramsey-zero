"""Command line interface.

  python -m ramsey_zero solve 5 5 --n 42 --time 60
  python -m ramsey_zero solve 3 3 3 3 --n 50 --jobs 4          (four colours, four workers)
  python -m ramsey_zero climb 4 6 --from 25 --to 36 --time-per-n 120
  python -m ramsey_zero verify certificates/R5-5_n42.txt
  python -m ramsey_zero compare results/R4-6_n35.txt r46_35some.g6   (is my graph a known one?)
  python -m ramsey_zero surgery 3 23 --from "circulant 150:5,15,18,24,25,26,32,60,68,70,74" --n 140 --free "mod 5=0"
                                                                     (needs: pip install python-sat)
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time

import numpy as np

from .solver import Config, solve
from .verify import graph_of, load_coloring, save_coloring, to_graph6, verify


def _name(ks, n):
    return f"R{'-'.join(map(str, ks))}_n{n}"


def _rname(ks):
    return "R(" + ",".join(map(str, ks)) + ")"


def _save(res, ks, n, outdir):
    path = os.path.join(outdir, _name(ks, n) + ".txt")
    meta = {"certifies": f"{_rname(ks)} >= {n + 1}", "route": res.route,
            "seconds": round(res.seconds, 3), "clique_numbers": res.verification["clique_numbers"],
            "found": time.strftime("%Y-%m-%d %H:%M:%S")}
    if not res.verification.get("complete", True):
        meta["verification"] = "full recount in C only; run the verify command for the independent check"
    if res.record:
        meta["note"] = "beats the best published lower bound known to this program"
    if len(ks) == 2:
        meta["graph6"] = to_graph6(graph_of(res.coloring, 0))
    save_coloring(path, res.coloring, ks, meta)
    return path


def _save_best(res, ks, n, outdir):
    if res.best_coloring is None:
        return None
    path = os.path.join(outdir, _name(ks, n) + "_best.txt")
    save_coloring(path, res.best_coloring, ks, {"status": "NOT a valid colouring: best near-solution",
                                                "weighted_violations": res.best_score})
    return path


def _check(a):
    if any(k < 2 for k in a.ks):
        sys.exit("every forbidden clique size must be at least 2")
    if len(a.ks) > 8:
        sys.exit("at most 8 colours are supported")


def _common(a, time_s, seed):
    kw = dict(time=time_s, seed=seed, jobs=a.jobs, exact=not a.no_exact, verbose=not a.quiet,
              known="warn" if a.ignore_known else "stop", learn=a.learn)
    if getattr(a, "routes", ""):
        kw["routes"] = tuple(a.routes.split(","))
    if getattr(a, "flat_weights", False):
        kw["weights"] = "flat"
    if getattr(a, "init", ""):
        kw["init"] = a.init
    if a.spaces:
        kw["spaces"] = a.spaces
    return kw


def cmd_solve(a):
    _check(a)
    if not 1 <= a.n <= 512:
        sys.exit("n must be between 1 and 512")
    res = solve(a.ks, a.n, **_common(a, a.time, a.seed))
    name = _rname(a.ks)
    if res.solved:
        path = _save(res, a.ks, a.n, a.out)
        print(f"FOUND: {name} > {a.n}  [{res.seconds:.2f}s via {res.route}]  -> {path}")
        if res.record:
            print(f"NEW LOWER BOUND? {name} >= {a.n + 1} beats the best published bound in this program's "
                  "table. Check the current literature before claiming it.")
        if len(a.ks) == 2:
            print("graph6:", to_graph6(graph_of(res.coloring, 0)))
        return 0
    if res.impossible:
        print(f"PROVEN: no colouring of K_{a.n} exists, so {name} <= {a.n}  [{res.seconds:.2f}s]")
        print(f"  proof: {res.proof}")
        return 0
    if res.known_impossible:
        print(f"KNOWN: {res.note} (not re-proven here; --ignore-known searches anyway)")
        return 0
    best = _save_best(res, a.ks, a.n, a.out)
    print(f"not found within {a.time:.0f}s (and not proven impossible); "
          f"best weighted violation score {res.best_score:g}")
    if best:
        print(f"best near-solution saved to {best} (continue from it with --init {best})")
    return 1


def cmd_climb(a):
    _check(a)
    prev = None
    best_n = None
    name = _rname(a.ks)
    for n in range(a.n_from, min(a.n_to, 512) + 1):
        res = solve(a.ks, n, valid_below=prev, **_common(a, a.time_per_n, a.seed + n))
        if res.impossible:
            print(f"n={n}: PROVEN impossible in {res.seconds:.2f}s -- {res.proof}")
            if best_n == n - 1:
                print(f"so {name} = {n} exactly: a colouring of K_{n - 1} was found and K_{n} has none")
            else:
                print(f"so {name} <= {n}")
            break
        if res.known_impossible:
            print(f"n={n}: stopped -- {res.note} (not re-proven here; --ignore-known searches anyway)")
            break
        if not res.solved:
            best = _save_best(res, a.ks, n, a.out)
            print(f"stopped: no colouring of K_{n} found in {a.time_per_n:.0f}s (not proven impossible either)"
                  + (f"; best near-solution saved to {best}" if best else ""))
            break
        path = _save(res, a.ks, n, a.out)
        flag = "  ** beats the best published lower bound in this program's table **" if res.record else ""
        print(f"n={n}: found in {res.seconds:.2f}s via {res.route} -> {path}{flag}", flush=True)
        prev, best_n = res.coloring, n
    if best_n:
        print(f"largest certified: {name} >= {best_n + 1}")
    return 0


def cmd_verify(a):
    col, header = load_coloring(a.file)
    ks = a.ks or header.get("ks")
    if not ks:
        print("need --ks (forbidden clique sizes)")
        return 2
    if col.shape[0] > 90:
        print("checking (pure Python; large instances can take minutes) ...", flush=True)
    res = verify(col, ks)
    print(json.dumps({k: v for k, v in res.items() if k != "witness_cliques"}))
    if res["valid"]:
        print(f"VALID: certifies {_rname(ks)} >= {col.shape[0] + 1}")
        return 0
    print("INVALID: monochromatic forbidden cliques:", res.get("witness_cliques"))
    return 1


def cmd_compare(a):
    """Is the graph of colour 0 in a certificate isomorphic to a graph in a graph6 file?"""
    try:
        import networkx as nx
    except ImportError:
        print("the compare command needs networkx: pip install networkx")
        return 2
    from .verify import from_graph6
    col, _ = load_coloring(a.file)
    mine = graph_of(col, a.colour)

    def nxg(adj):
        g = nx.from_numpy_array(np.asarray(adj))
        tri = nx.triangles(g)
        for v in g.nodes:                       # vertex invariants speed up the matching a lot
            g.nodes[v]["inv"] = (g.degree[v], tri[v])
        return g

    def key(g):
        return (g.number_of_nodes(), g.number_of_edges(), sorted(g.nodes[v]["inv"] for v in g.nodes))

    g0 = nxg(mine)
    k0 = key(g0)
    same = lambda x, y: x["inv"] == y["inv"]
    with open(a.known) as f:
        lines = [ln.strip() for ln in f if ln.strip() and not ln.startswith(">>")]
    hits = []
    for i, ln in enumerate(lines):
        adj = from_graph6(ln)
        if adj.shape[0] != mine.shape[0]:
            continue
        for label, cand in (("graph", adj), ("complement", 1 - adj - np.eye(adj.shape[0], dtype=adj.dtype))):
            g1 = nxg(cand)
            if key(g1) == k0 and nx.is_isomorphic(g0, g1, node_match=same):
                hits.append((i + 1, label))
    n_same = sum(1 for ln in lines if from_graph6(ln).shape[0] == mine.shape[0])
    if hits:
        print(f"KNOWN: colour {a.colour} of {a.file} is isomorphic to "
              + ", ".join(f"the {lab} of graph {i}" for i, lab in hits) + f" in {a.known}")
        return 0
    print(f"NEW: colour {a.colour} of {a.file} ({mine.shape[0]} vertices, {int(mine.sum()) // 2} edges) is not "
          f"isomorphic to any of the {n_same} graphs on {mine.shape[0]} vertices in {a.known}, nor to their complements")
    return 0


def _unique(path):
    """A file name not used yet, reserved by creating it (so parallel runs never share one)."""
    base, ext = os.path.splitext(path)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    i = 1
    while True:
        p = path if i == 1 else f"{base}_{i}{ext}"
        try:
            with open(p, "x"):
                pass
            return p
        except FileExistsError:
            i += 1


def _save_surgery(res, k, src_desc, case, outdir, t0):
    """Recount, verify and save a graph found by surgery.  Returns the certificate path."""
    from .core import count_monochromatic
    from . import known
    adj = res.adjacency
    n = adj.shape[0]
    ks = [3, k]
    col = np.where(adj == 1, 0, 1).astype(np.int8)
    np.fill_diagonal(col, -1)
    recount = count_monochromatic(col, ks)
    if recount.sum() != 0:
        print(f"WARNING: a full recount finds forbidden cliques {recount.tolist()}: not saved")
        return None
    budget = max(60.0, 0.25 * (time.time() - t0))
    print(f"full recount in C: no triangle, no independent {k}-set; independent pure-Python check "
          f"(up to {budget:.0f}s) ...", flush=True)
    v = verify(col, ks, time_limit=budget)
    if v["valid"] is False:
        print(f"WARNING: verification failed: {v}")
        return None
    g6 = to_graph6(adj)
    meta = {"certifies": f"R(3,{k}) >= {n + 1}", "route": f"surgery ({case})",
            "seconds": round(res.seconds, 1), "clique_numbers": v["clique_numbers"],
            "construction": res.construction(src_desc), "found": time.strftime("%Y-%m-%d %H:%M:%S")}
    if not v.get("complete", True):
        meta["verification"] = "full recount in C only; run the verify command for the independent check"
    status, note = known.describe(ks, n)
    if status == "record":
        meta["note"] = "beats the best published lower bound known to this program"
    meta["graph6"] = g6
    path = _unique(os.path.join(outdir, _name(ks, n) + "_surgery.txt"))
    save_coloring(path, col, ks, meta)
    with open(os.path.splitext(path)[0] + ".g6", "w") as f:
        f.write(g6 + "\n")
    print(f"FOUND: R(3,{k}) > {n}  [{res.seconds:.0f}s, {res.iterations} candidates]  -> {path}")
    print("  " + meta["construction"])
    if v["valid"]:
        print(f"  independent check: clique numbers {v['clique_numbers']}")
    else:
        print(f"  the pure-Python check did not finish in {budget:.0f}s: complete it with  "
              f"python -m ramsey_zero verify {path}")
    if status == "record":
        print(f"NEW LOWER BOUND? R(3,{k}) >= {n + 1} beats the best published bound in this program's "
              "table. Check the current literature before claiming it.")
    return path


def cmd_surgery(a):
    from .surgery import Surgery, ap_scan_steps, class_scan_cases, is_circulant, load_source, parse_vertices
    from . import known
    if len(a.ks) != 2 or a.ks[0] != 3 or a.ks[1] < 3:
        sys.exit("surgery builds (3,k)-graphs: give the forbidden sizes as  3 k  (e.g. surgery 3 23 ...)")
    k = a.ks[1]
    try:
        G, src_desc = load_source(a.source)
    except (OSError, ValueError) as e:
        sys.exit(f"cannot read the source graph: {e}")
    N = G.shape[0]
    h = N - a.n + (1 if a.new_vertex else 0)
    if h < 0:
        sys.exit(f"the target has more vertices than the source ({N}" + (" + 1" if a.new_vertex else "") + ")")
    print(f"source: {src_desc}, {N} vertices; target: (3,{k})-graph on {a.n} vertices "
          f"(delete {h}" + (", add one new vertex)" if a.new_vertex else ")"))
    print("literature:", known.describe([3, k], a.n)[1])
    try:
        cases = []
        if a.delete:
            pool = parse_vertices(a.delete, N)
            if len(pool) != h:
                sys.exit(f"--delete lists {len(pool)} vertices, but {N} -> {a.n} needs {h} deletions")
            if not a.free:
                sys.exit("give --free (the vertices whose pairs may be rewired)")
            cases.append((f"free {a.free}, delete {a.delete}", parse_vertices(a.free, N), pool))
        elif a.scan and a.ap_length:
            if not is_circulant(G):
                print("note: the source is not a circulant in its labelling; progressions start at 0 only")
            if not h + 2 <= a.ap_length <= N:
                sys.exit(f"--ap-length must be between {h + 2} and {N}")
            for st in ap_scan_steps(N):
                spec = f"ap {st}:{a.ap_length}"
                try:
                    free = parse_vertices(spec, N)
                except ValueError:
                    continue                     # the progression wraps onto itself
                pool = parse_vertices(a.pool, N) if a.pool else free
                cases.append((f"free {spec}, pool " + (a.pool or "the same"), free, pool))
            print(f"scan: {len(cases)} progressions of {a.ap_length} vertices, {a.time:.0f}s each")
        elif a.scan:
            circ = is_circulant(G)
            for m in class_scan_cases(N, h, a.max_free):
                for r in ([0] if circ else range(m)):
                    cls = [v for v in range(N) if v % m == r]
                    pool = parse_vertices(a.pool, N) if a.pool else cls
                    cases.append((f"free mod {m}={r}, pool " + (a.pool or "the same"), cls, pool))
            if not cases:
                sys.exit(f"no residue class of {N} has between {h + 2} and {a.max_free} vertices")
            print(f"scan: {len(cases)} cases" + ("" if circ else " (the source is not a circulant: every residue"
                                                                  " class is tried)") + f", {a.time:.0f}s each")
        else:
            if not a.free:
                sys.exit("give --free (e.g. --free 'mod 5=0'), or --scan to try every residue class")
            free = parse_vertices(a.free, N)
            pool = parse_vertices(a.pool, N) if a.pool else free
            cases.append((f"free {a.free}, pool {a.pool or 'the free set'}", free, pool))
    except ValueError as e:
        sys.exit(str(e))
    t0 = time.time()
    for name, free, pool in cases:
        print(f"[{time.time() - t0:7.0f}s] {name}", flush=True)
        if len(pool) < h:
            print(f"  skipped: the pool has only {len(pool)} vertices")
            continue
        s = Surgery(G, k, free, pool, h, new_vertex=a.new_vertex, seed=a.seed,
                    log=(lambda *m: None) if a.quiet else print)
        res = s.run(a.time)
        if res.status == "found":
            _save_surgery(res, k, a.source if a.source.lower().startswith("circulant") else src_desc,
                          name, a.out, t0)
            return 0
        if res.status == "unsat":
            why = res.note + (f": {res.blocking_set}" if res.blocking_set else "")
            print(f"  UNSAT after {res.iterations} candidates, {res.seconds:.0f}s -- {why}")
        else:
            print(f"  undecided after {res.iterations} candidates, {res.seconds:.0f}s"
                  + (f" -- {res.note}" if res.note else ""))
            if res.adjacency is not None:
                os.makedirs(a.out, exist_ok=True)
                path = _unique(os.path.join(a.out, _name([3, k], res.adjacency.shape[0]) + "_candidate.g6"))
                with open(path, "w") as f:
                    f.write(to_graph6(res.adjacency) + "\n")
                print(f"  unproven candidate saved to {path}: check it with  python -m ramsey_zero verify "
                      f"{path} --ks 3 {k}")
    print("no graph found" + (" in any case" if len(cases) > 1 else ""))
    return 1


def _shared_options(p):
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--jobs", type=int, default=1, help="parallel workers (0 = one per CPU core)")
    p.add_argument("--no-exact", action="store_true", help="do not run the complete full-space search")
    p.add_argument("--ignore-known", action="store_true",
                   help="search even if published results say the target is impossible")
    p.add_argument("--learn", action="store_true", help="policy-guided tabu starts on symmetric spaces")
    p.add_argument("--spaces", default="", help="only symmetric spaces whose name matches, e.g. 'circ*' "
                                                "or 'circ*,D*' (names are printed by the solver)")
    p.add_argument("--out", default="results")
    p.add_argument("--quiet", action="store_true")


def main(argv=None):
    p = argparse.ArgumentParser(prog="ramsey_zero", description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("solve", help="find a colouring of K_n avoiding K_{k_c} in colour c")
    s.add_argument("ks", type=int, nargs="+", help="forbidden clique sizes, one per colour")
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--time", type=float, default=60.0)
    s.add_argument("--flat-weights", action="store_true", help="unweighted violation count")
    s.add_argument("--routes", default="", help="subset of sym,weak,descend,ascend,full")
    s.add_argument("--init", default="", help="start from this file: a colouring on n vertices (local "
                                              "search starts there) or valid colourings on n-1 vertices "
                                              "(the ascend route extends them); certificate or graph6 (.g6)")
    _shared_options(s)
    s.set_defaults(fn=cmd_solve)

    c = sub.add_parser("climb", help="solve n = from..to, feeding each colouring to the next size")
    c.add_argument("ks", type=int, nargs="+")
    c.add_argument("--from", dest="n_from", type=int, required=True)
    c.add_argument("--to", dest="n_to", type=int, required=True)
    c.add_argument("--time-per-n", type=float, default=60.0)
    _shared_options(c)
    c.set_defaults(fn=cmd_climb)

    g = sub.add_parser("surgery", help="(3,k)-graphs from a (3,k+1)-graph: delete vertices and rewire the "
                                       "pairs inside a free set (needs python-sat)")
    g.add_argument("ks", type=int, nargs="+", help="3 k: the target is a triangle-free graph with no "
                                                   "independent k-set")
    g.add_argument("--from", dest="source", required=True,
                   help="source graph: a file (certificate, matrix or graph6; its triangle-free colour is "
                        "used) or 'circulant N:d1,d2,...'")
    g.add_argument("--n", type=int, required=True, help="number of vertices of the target")
    g.add_argument("--free", default="", help="vertices whose pairs may be rewired: 'mod 5=0', 'mod 6=0,3', "
                                              "'ap 7:60' (0, 7, 14, ... mod N), '0-49', '0,5,10-60:5' or 'all'")
    g.add_argument("--pool", default="", help="vertices that may be deleted (default: the free set)")
    g.add_argument("--delete", default="", help="delete exactly these vertices (instead of a pool)")
    g.add_argument("--new-vertex", action="store_true", help="also add one vertex joined freely to the rest")
    g.add_argument("--scan", action="store_true", help="try every residue class mod a divisor of the source "
                                                       "order as the free set and pool")
    g.add_argument("--max-free", type=int, default=75, help="--scan: largest class size tried (default 75)")
    g.add_argument("--ap-length", type=int, default=0,
                   help="--scan over progressions instead of classes: free set = 'ap s:L' for every step s "
                        "(for a prime order, where there are no classes)")
    g.add_argument("--time", type=float, default=600.0, help="seconds per case (default 600)")
    g.add_argument("--seed", type=int, default=0)
    g.add_argument("--out", default="results")
    g.add_argument("--quiet", action="store_true")
    g.set_defaults(fn=cmd_surgery)

    v = sub.add_parser("verify", help="independently check a saved colouring")
    v.add_argument("file")
    v.add_argument("--ks", type=int, nargs="+")
    v.set_defaults(fn=cmd_verify)

    q = sub.add_parser("compare", help="check whether a found graph is isomorphic to a graph in a graph6 "
                                       "file (needs networkx)")
    q.add_argument("file", help="certificate written by solve or climb")
    q.add_argument("known", help="graph6 file, e.g. r46_35some.g6 from McKay's Ramsey graph page")
    q.add_argument("--colour", type=int, default=0, help="which colour class to compare (default 0)")
    q.set_defaults(fn=cmd_compare)

    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
