"""Rebuild and check the copy-construction certificates in this folder.

Five copies (pentagon), R5-*.g6: each vertex x of a triangle-free base graph G becomes the five
vertices 5x+i; a fiber is a pentagon (i ~ i+-2 mod 5); an edge xy of G becomes all 25 pairs;
x < y not adjacent becomes the matching 5x+i ~ 5y+(i+1 mod 5).  No K5; independence number
alpha(G) + 3.

Six copies (Beisel), R3-3-26_n840*.g6, three graph6 lines (red, white, blue): vertex 6x+i is
copy i of x, half i // 3, position i % 3.  Inside a fiber: white between the halves, blue inside
a half.  Edge xy of G: red.  x < y not adjacent: white when same half and position(y) -
position(x) = 1 (mod 3), blue otherwise.  Red and white have no triangle; the largest blue
clique has alpha(G) + 3 vertices.

Checks: the base has no triangle and independence number exactly k-1 (complete search); the
certificate equals the rebuild from its base; no K5 (number of triangles inside the common
neighbourhood of every edge, which is 10 times the number of K5) or no red / white triangle;
an explicit independent set or blue clique of size alpha(G) + 3; and the counting lemmas behind
the upper bounds, by brute force over all label patterns.  RamseyZero's own `verify` command
cannot check graphs this large (its C counter stops at 512 vertices, and counting independent
sets of this size is out of reach), so these certificates are checked through their construction.

usage: python certificates/check_copies.py [--quick]     (--quick skips the K5 counts)
Takes about 10 minutes in full on one core, most of it the K5 counts and the base proofs.
"""
import itertools
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np  # noqa: E402
from ramsey_zero.core import find_independent_set  # noqa: E402
from ramsey_zero.verify import from_graph6, load_coloring  # noqa: E402

FIVE = [  # certificate, base graph, k: the base has no independent k-set
    ("R5-20_n460.g6", "bases/R3-17_n92.g6", 17),
    ("R5-21_n500.g6", "bases/R3-18_n100.g6", 18),
    ("R5-22_n525.g6", "R3-19_n105.txt", 19),
    ("R5-22_n540.g6", "bases/R3-19_n108.g6", 19),
    ("R5-25_n650.g6", "bases/R3-22_n130.g6", 22),
    ("R5-26_n700.g6", "R3-23_n140.g6", 23),
    ("R5-26_n700_surgery.g6", "R3-23_n140_surgery.g6", 23),
    ("R5-27_n750.g6", "bases/R3-24_n150.g6", 24),
]
SIX = [
    ("R3-3-26_n840.g6", "R3-23_n140.g6", 23),
    ("R3-3-26_n840_surgery.g6", "R3-23_n140_surgery.g6", 23),
]


def load_base(path):
    """The triangle-free colour class of a certificate, or a graph6 graph."""
    if path.endswith(".g6"):
        return np.array(from_graph6(open(path).read().split()[0]), dtype=np.int8)
    col = np.asarray(load_coloring(path)[0])
    for c in sorted(set(np.unique(col).tolist()) - {-1}):
        a = (col == c).astype(np.int8)
        np.fill_diagonal(a, 0)
        if not triangles(a):
            return a
    raise ValueError(f"{path}: no triangle-free colour")


def triangles(A):
    A = A.astype(np.int64)
    return int(np.trace(A @ A @ A)) // 6


def five_lift(G):
    n = G.shape[0]
    H = np.zeros((5 * n, 5 * n), dtype=np.int8)
    for x in range(n):
        for i in range(5):
            for j in ((i + 2) % 5, (i - 2) % 5):
                H[5 * x + i, 5 * x + j] = 1
        for y in range(x + 1, n):
            if G[x, y]:
                H[5 * x:5 * x + 5, 5 * y:5 * y + 5] = 1
                H[5 * y:5 * y + 5, 5 * x:5 * x + 5] = 1
            else:
                for i in range(5):
                    u, v = 5 * x + i, 5 * y + (i + 1) % 5
                    H[u, v] = H[v, u] = 1
    return H


def six_lift(G):
    n = G.shape[0]
    red = np.zeros((6 * n, 6 * n), dtype=np.int8)
    white = np.zeros_like(red)
    for x in range(n):
        for i, j in itertools.combinations(range(6), 2):
            if i // 3 != j // 3:
                white[6 * x + i, 6 * x + j] = white[6 * x + j, 6 * x + i] = 1
        for y in range(x + 1, n):
            if G[x, y]:
                red[6 * x:6 * x + 6, 6 * y:6 * y + 6] = 1
                red[6 * y:6 * y + 6, 6 * x:6 * x + 6] = 1
            else:
                for i in range(6):
                    for j in range(6):
                        if i // 3 == j // 3 and (j % 3 - i % 3) % 3 == 1:
                            white[6 * x + i, 6 * y + j] = white[6 * y + j, 6 * x + i] = 1
    blue = (1 - red - white).astype(np.int8)
    np.fill_diagonal(blue, 0)
    return red, white, blue


def k5_count(H):
    A = H.astype(np.int64)
    total = 0
    for u, v in zip(*np.nonzero(np.triu(A, 1))):
        C = np.nonzero(A[u] & A[v])[0]
        if len(C) >= 3:
            B = A[np.ix_(C, C)]
            total += int(np.einsum("ij,jk,ki->", B, B, B)) // 6
    return total // 10


def five_lemma():
    """Fiber pentagon: independent sets have at most 2 vertices, the pairs are {s, s+1}; pairs
    at fibers x < y need ({s_x, s_x+1} + 1) disjoint from {s_y, s_y+1}.  At most 3 pairs."""
    ind = [S for r in range(6) for S in itertools.combinations(range(5), r)
           if all((v - u) % 5 not in (2, 3) for u, v in itertools.combinations(S, 2))]
    assert max(map(len, ind)) == 2

    def ok(a, b):
        return not ({(a + 1) % 5, (a + 2) % 5} & {b, (b + 1) % 5})
    return max(m for m in range(1, 7) if any(all(ok(s[i], s[j]) for i, j in itertools.combinations(range(m), 2))
                                             for s in itertools.product(range(5), repeat=m)))


def six_lemma():
    """Blue inside one half of a fiber: nonempty position sets R in Z3; fibers x < y using the
    same half need (R_x + 1) disjoint from R_y.  Extra vertices beyond one per fiber: 2 for a
    half used by one fiber, 1 for a half used by 2 to 5 fibers (pairwise rule, so any number)."""
    subsets = [set(S) for r in (1, 2, 3) for S in itertools.combinations(range(3), r)]

    def ok(A, B):
        return not ({(a + 1) % 3 for a in A} & B)
    return {m: max(sum(len(R) - 1 for R in seq) for seq in itertools.product(subsets, repeat=m)
                   if all(ok(seq[a], seq[b]) for a, b in itertools.combinations(range(m), 2))) for m in range(1, 6)}


def check_base(G, k, cache={}):
    key = G.tobytes()
    if key not in cache:
        I = find_independent_set(G, k - 1)
        cache[key] = (triangles(G) == 0 and isinstance(I, list) and find_independent_set(G, k) is None, I)
    return cache[key]


def main():
    quick = "--quick" in sys.argv[1:]
    failures = 0
    runs = five_lemma()
    ex = six_lemma()
    print(f"counting lemmas: at most {runs} doubled fibers (five copies); extra blue vertices per half "
          f"{ex[1]} for one fiber, {[ex[m] for m in range(2, 6)]} for 2..5 fibers (six copies)")
    lemma_ok = runs == 3 and ex[1] == 2 and all(ex[m] == 1 for m in range(2, 6))
    failures += not lemma_ok
    for name, base, k in FIVE:
        t = time.time()
        G = load_base(os.path.join(HERE, base))
        base_ok, I = check_base(G, k)
        H = np.array(from_graph6(open(os.path.join(HERE, name)).read().split()[0]), dtype=np.int8)
        same = np.array_equal(H, five_lift(G))
        J = []
        for t_, x in enumerate(sorted(I)):
            J += [5 * x + i for i in ([(0, 1), (4, 0), (3, 4)][t_] if t_ < 3 else (3,))]
        j_ok = len(J) == k + 2 and all(H[u, v] == 0 for u, v in itertools.combinations(J, 2))
        k5 = "skipped" if quick else k5_count(H)
        ok = base_ok and same and j_ok and (quick or k5 == 0)
        failures += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {name}: R(5,{k + 3}) >= {H.shape[0] + 1}; base {base} alpha {k - 1} "
              f"({'ok' if base_ok else 'FAILED'}); rebuild {'identical' if same else 'DIFFERENT'}; K5: {k5}; "
              f"independent {k + 2}-set {'ok' if j_ok else 'FAILED'}  ({time.time() - t:.0f}s)", flush=True)
    for name, base, k in SIX:
        t = time.time()
        G = load_base(os.path.join(HERE, base))
        base_ok, I = check_base(G, k)
        lines = open(os.path.join(HERE, name)).read().split()
        red, white, blue = (np.array(from_graph6(s), dtype=np.int8) for s in lines)
        r2, w2, b2 = six_lift(G)
        same = len(lines) == 3 and np.array_equal(red, r2) and np.array_equal(white, w2) and np.array_equal(blue, b2)
        N = red.shape[0]
        total = red.astype(int) + white + blue
        part = bool((total[~np.eye(N, dtype=bool)] == 1).all() and not total.diagonal().any())
        tri = (triangles(red), triangles(white))
        X = sorted(I)        # a blue clique of size k + 2: three copies at X[0], two and then one copy at the rest
        K = [6 * X[0] + i for i in (0, 1, 2)] + [6 * X[1] + 3, 6 * X[1] + 4] + [6 * x + 3 for x in X[2:]]
        k_ok = len(K) == k + 2 and all(blue[u, v] == 1 for u, v in itertools.combinations(K, 2))
        ok = base_ok and same and part and tri == (0, 0) and k_ok
        failures += not ok
        print(f"{'OK  ' if ok else 'FAIL'} {name}: R(3,3,{k + 3}) >= {N + 1}; base alpha {k - 1} "
              f"({'ok' if base_ok else 'FAILED'}); rebuild {'identical' if same else 'DIFFERENT'}; colours partition "
              f"the pairs: {part}; red / white triangles {tri}; blue {k + 2}-clique {'ok' if k_ok else 'FAILED'}  "
              f"({time.time() - t:.0f}s)", flush=True)
    print("all certificates check out" if not failures else f"{failures} FAILED")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
