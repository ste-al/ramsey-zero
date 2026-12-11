# RamseyZero

A zero-knowledge search system for Ramsey colourings. Give it forbidden clique sizes and a
number of vertices, for example `(5,5)` and `n = 42`, and it looks for an `n x n` colour
matrix with no forbidden monochromatic clique. Such a matrix proves `R(5,5) > 42`.

It starts with no stored graphs and no hand-picked constructions. Every colouring it reports
is recounted in full and then re-checked by an independent exact verifier. When a target is
impossible it says so, with a proof where it can find one.

```bash
git clone https://github.com/ste-al/ramsey-zero && cd ramsey-zero
pip install numpy                                  # plus a C compiler, see below

python -m ramsey_zero solve 5 5 --n 42             # R(5,5) >= 43, about 1 s
python -m ramsey_zero solve 3 3 3 3 --n 50         # four colours: R(3,3,3,3) >= 51
python -m ramsey_zero solve 6 6 --n 101            # R(6,6) >= 102
python -m ramsey_zero solve 3 20 --n 110 --time 300 --jobs 4
python -m ramsey_zero climb 3 3 --from 3 --to 10   # finds K_3..K_5, proves K_6 impossible: R(3,3) = 6
python -m ramsey_zero climb 4 6 --from 30 --to 36 --time-per-n 600 --jobs 0   # 0 = all cores
python -m ramsey_zero verify certificates/R5-5_n42.txt
python certificates/check_copies.py                # rebuild and check the copy-construction certificates
python -m ramsey_zero compare results/R4-6_n35.txt r46_35some.g6   # is my graph a known one?
python -m ramsey_zero surgery 3 23 --from "circulant 150:5,15,18,24,25,26,32,60,68,70,74" --n 140 --free "mod 5=0"
                                                   # R(3,23) >= 141 from a (3,24)-graph, about 4 min
python tests/test_core.py && python bench.py
```

Requirements: Python 3.9+, NumPy and a C compiler (gcc or clang); the `surgery` command also
needs `pip install python-sat` (wheels exist for Windows). The C core compiles itself
on first import. On Windows use a 64-bit MinGW-w64 gcc (WinLibs or MSYS2 UCRT64) on PATH, or
set `CC` to its full path; the DLL it builds needs only KERNEL32 and the C runtime.

Layout: `ramsey_zero/` the package, `tests/` the test suite, `certificates/` colourings found
while testing (each re-verified), `benchmark/` the reference benchmark. Your own runs write
to `results/`, which git ignores. MIT licence, see `LICENSE`.

## What it finds

All times are wall-clock seconds on one core of a 2-core cloud VM, starting from nothing.

**Benchmark** (3 seeds each, all 48 runs solved; `python bench.py`, reference output in
`benchmark/`). It covers every exact value up to R(3,9), R(4,5) and R(3,3,4), and five
current records.

| certifies | vertices | median s | max s | found by |
|---|---|---|---|---|
| R(3,3) >= 6 ... R(3,7) >= 23 (five targets) | 5 to 22 | 0.00 to 0.01 | 0.02 | circulant, weak symmetry |
| R(3,8) >= 28 | 27 | 0.83 | 0.91 | local search (ascend, full, weak) |
| R(3,9) >= 36 | 35 | 0.07 | 0.07 | circulant with multiplier 11 |
| R(4,4) >= 18, R(4,5) >= 25 | 17, 24 | 0.00 | 0.1 | circulant, weak symmetry |
| R(3,3,3) >= 17, R(3,3,4) >= 30 | 16, 29 | 0.00, 0.07 | 0.07 | GF(16) cubic classes, circulant |
| R(5,5) >= 43 (record) | 42 | 1.5 | 1.5 | circulant on 43, delete a vertex, repair |
| R(4,7) >= 49 (record) | 48 | 3.5 | 5.6 | circulant near-solution, repair |
| R(6,6) >= 102 (record) | 101 | 0.15 | 0.16 | circulant with multiplier 4 (Paley-like) |
| R(3,3,3,3) >= 51 (record) | 50 | 3.9 | 23.3 | 3 blocks of Z4 x Z4 plus 2 fixed points |
| R(4,4,4) >= 128 (record) | 127 | 0.16 | 0.16 | circulant with multiplier 5 |

**More published record sizes matched** (one run each, 120 s limit). The certificates are
in `certificates/`, each re-checked by the independent verifier.

| certifies | vertices | seconds | found in |
|---|---|---|---|
| R(3,16) >= 82 | 81 | 1.4 | Z27 x Z3 |
| R(3,17) >= 92 (the record until May 2026, now 93) | 91 | 11.8 | circulant |
| R(3,19) >= 106 (the record until Dec 2026, now 109) | 105 | 27.8 with two workers | circulant |
| R(3,20) >= 111 | 110 | 18.2 | Z11:Z10 (a Frobenius group) |
| R(4,9) >= 73 | 72 | 29.9 | two blocks of Z3:Z12 |
| R(4,10) >= 92 | 91 | 39.0 | circulant |
| R(4,12) >= 128 | 127 | 0.5 | circulant with multiplier 5 |
| R(3,3,5) >= 45 | 44 | 0.1 | circulant |
| R(3,4,4) >= 55 | 54 | 1.4 | circulant |

Together with the five in the benchmark, that is 12 current record sizes. On one core,
R(3,19) took 127 s in one run and was not found within 120 s in another. Multi-hour `climb`
runs on a desktop have also matched R(3,10) >= 40 (39 vertices) and R(4,6) >= 36 (35
vertices), two of the hardest small records.

**Not matched within 120 s** (best weighted number of violated cliques in brackets): R(4,6)
with 35 vertices (7) and R(3,10) with 39 (8), both matched later by multi-hour runs; further
off on R(3,11) with 46 (27), R(3,3,6) with 60 (34), R(3,12) with 52 (41), R(5,6) with 58
(89), R(3,4,5) with 88 (115), R(3,3,3,4) with 96 (123), R(4,8) with 58 (252) and R(3,3,7)
with 84 (292); far off on R(3,13), R(3,14), R(3,15), R(3,18), R(4,11), R(5,8), R(6,7) and
R(6,8). No colouring beyond a published bound has been found.

**Impossible targets** end quickly instead of running to the time limit. `climb 3 3 --from 3
--to 10` finds K_3 to K_5, proves K_6 impossible and prints `R(3,3) = 6 exactly`. A target
ruled out only by the literature, such as K_18 for (3,6), is reported as known impossible.

## How it works

Two tiers share the clock, and proofs run alongside.

**Tier S: complete search on symmetric spaces.** For the given `n` the program builds a
catalogue of up to 64 search spaces. Each one is the set of colourings invariant under a
group: circulants, circulants with multipliers (Paley-like), cyclotomic classes of GF(q),
Cayley colourings of abelian and metacyclic groups (dihedral, Frobenius), and the same
groups acting on 2 to 6 blocks with up to 2 fixed points. The variables are the edge orbits,
typically 5 to 250 of them instead of thousands of edges.

Each space is handed to one algorithm, `OrbitSearch`: depth-first search with forward
checking, smallest-domain-first, conflict-driven ordering and restarts. It ends in one of
two ways. Either it finds a colouring, or it exhausts the space, which proves that no
colouring with that symmetry exists; the space is then retired. Most spaces are decided in
milliseconds, so the time goes to the few that stay open.

For each trial colour, the search checks the common neighbours of a representative edge.
Their number settles triangle tests and rules out larger cliques when too few vertices
remain. Only the remaining trials need to add the orbit and search inside that neighbourhood.
For tied edges without a guaranteed symmetry, the search checks every edge in the variable.

**Tier L: local search, chosen by a bandit.** Tabu search with exact incremental
bookkeeping, on four kinds of arm:

* `weak`: colourings with a small symmetry group (one involution, Z_3, Z_4, Z_5 or Z_7),
  moved a whole orbit at a time;
* `descend+d`: take a near-solution on a circulant with `n+d` vertices, delete the `d`
  worst vertices, repair;
* `ascend`: take a colouring on `n-1` vertices, try every one-vertex extension exactly,
  otherwise add a vertex and repair;
* `full`: the plain edge space.

A UCB bandit learns from the outcomes which arm deserves the next time slice.

**Proofs and reporting.** Before searching, the Greenwood-Gleason recursion is checked; it
settles targets such as K_6 for (3,3) at once. For `n <= 64` a complete search of the full
space with lex-leader symmetry breaking runs alongside and can prove small cases impossible.
A table of published bounds is used for reporting only: it stops a search for a target the
literature rules out (`--ignore-known` searches anyway), and it flags a colouring that would
beat a published lower bound.

**Verification.** A claimed colouring is recounted from scratch in C with no symmetry and no
incremental state. Then `verify.py`, a pure-Python maximum-clique search that shares no code
with the search core, computes the clique number of every colour.

**Scheduling.** Tier S gets one share per open space against one per kind of local search,
at most 75%. Inside tier S the least-served space goes next, with time in proportion to
1 / (number of orbits). Several workers (`--jobs`) run the same portfolio with different
random seeds as threads; the C core releases the GIL.

## How this relates to AlphaGo Zero

The request behind this project was an AlphaGo-Zero-style learner. The honest summary after
two rounds of experiments: the learning that pays is small, and exact search does the work.

* What is learned from experience, starting from nothing: which local-search arm to pull
  (bandit), and which variables cause conflicts (the complete search reorders itself across
  restarts).
* An AlphaZero-style policy is included (`--learn`): a policy proposes an orbit colouring,
  tabu search improves it, the policy imitates the best results, with symmetric copies
  aligned first. Measured with it on and off on the same spaces and budgets, it changed
  nothing beyond seed noise, so it is off by default.
* Why Go and Ramsey differ: Go has two players, a cheap state and a learnable value. Here
  there is one player, the reward is zero until the last move, and an exact evaluation of a
  move costs microseconds, which no network can beat. Published work points the same way:
  the 2026 AlphaEvolve bounds were found by evolved local-search programs, and AlphaZero was
  matched by tabu search on a related extremal-graph problem (Mehrabian et al., 2024).

## What changed in version 2.1

* **`surgery`**: deletes vertices from a (3,k+1)-graph and rewires a chosen part of it into a
  (3,k)-graph, by SAT with independent sets added as clauses (see "Surgery" below). It
  rebuilds the 139- and 140-vertex R(3,23) witnesses from the published circulant in a few
  minutes.
* `find_independent_set` / `find_clique`: one set of a given size, or a proof that there is
  none, by branch and bound in C (about 1 minute to prove that the 139-vertex R(3,23) witness
  has no independent 23-set).
* The literature table now has R(8,12) >= 523 and R(7,16) >= 708.

## What changed in version 2

This version came out of a full review of version 1. New ideas were tried against the old
code on the same instances, and only measured wins were kept.

**Kept**

* **Complete search on symmetric spaces** (`OrbitSearch`) replaces tabu search as the main
  tool. Version 1 could only give up on a space; this one finds a colouring or proves there
  is none. It reproduces the published circulant Ramsey numbers and finds the four-colour
  record colouring in well under a second of its own search time.
* **A general catalogue of symmetric spaces** replaces the hand-written list of circulant
  variants. Winners outside the circulants so far: Z27 x Z3 for (3,16) on 81 vertices,
  Z11:Z10 for (3,20) on 110, and three blocks of Z4 x Z4 plus two fixed points for
  (3,3,3,3) on 50.
* **Smallest clique first.** In the complete search, trying the colour with the smallest
  forbidden clique first finds colourings 1.3 to 4 times sooner than a random order on the
  record circulants for (3,17), (3,19) and (4,10); largest-first is 3 to 8 times slower
  (8 seeds each).
* **Weak-symmetry local search**: whole-orbit moves under a small group. About 50 times
  faster than the full edge space on (4,5) with 24 vertices.
* **A mixed tabu kernel**: steps through a violated clique mixed with sampled best-of-150
  steps. It reaches lower plateaus than either kind alone and repairs the circulant
  near-solution of (4,7) on 48 vertices in about 0.01 s.
* **Interruptible clique counting**, so that time limits hold when a single count is slow.
* **Threads for `--jobs`** and a table of published bounds for reporting.

**Tried and dropped**

* The AlphaZero-style policy for tabu starts: no effect beyond seed noise, now off by default.
* Phase saving in the complete search: slower (median 0.9 s against 0.5 s on the
  four-colour record space).
* Restart schedules (geometric with factor 1.1, 1.2 and 1.5, Luby, inner-outer): the
  differences stayed inside the seed noise over 8 seeds on four record spaces. Geometric
  with factor 1.5 stays.
* Search depth as a predictor of which symmetric space holds a colouring: the winning space
  ranked first or second, but by a margin too small to act on (0.96 against 0.94).
* A time split driven by local-search speed: move rates did not separate useful local
  search from useless.
* Pure focused tabu and pure sampled tabu: the first stalls on plateaus, the second fails to
  close the last violations.
* Random-start local search on frontier instances: it stalls above zero on (4,6) with 35
  vertices (best 7 violations), (3,10) with 39 (best 3) and (5,6) with 58, in full and
  weak-symmetry spaces alike, within 150 s.

**Flaws found and fixed**

* **Crash in long runs.** A time slice was computed as `min_slice * 2 ** round`, which
  overflows after about 12,000 pulls, roughly half a day of running. Capped.
* **Time limits were not kept with large k.** One clique count cannot be split, and while a
  colouring is still bad the number of cliques can be astronomical. A 60 s run on (3,19)
  with 105 vertices took 83 s, with single steps of 20 to 48 s. Counting can now be
  interrupted, a step that runs out of time takes the best move seen so far, and an arm that
  still overruns its slice sits out later turns. The same run now ends at 60.0 s.
* **Complete search was starved in long runs.** The share of tier S decayed to 15% after
  the first minute, although every win that takes longer than a few seconds comes from it.
  The share is now fixed.
* **Slow, unbounded verification.** The pure-Python check of a 110-vertex colouring took
  30 s inside the time budget. It is now about three times faster (degeneracy ordering) and
  time-limited inside `solve`; the full recount in C always runs, and `verify` on the
  command line always completes.
* **Known-impossible targets ran until the time limit.** K_18 for (3,6) is ruled out by
  R(3,6) = 18, which the program cannot prove itself. It now stops and says so.
* A colouring that was not invariant under the space's group was accepted by the engine in
  local-search mode. It is rejected now.
* The space catalogue crashed for prime-power orders such as 27.
* Windows: `time.time()` can tick as coarsely as 15.6 ms, the size of the shortest slices; a
  high-resolution clock is used now. Old compiled cores no longer pile up in the package
  folder.

## Validation

`python tests/test_core.py` runs 31 tests in about a minute. The main ones:

* The C clique counter against brute force over all subsets; the symmetric counting formula
  against full counts; the incremental bookkeeping of every local-search mode against
  rebuilds, including searches interrupted in the middle of a step.
* `OrbitSearch` against brute force on more than a thousand small spaces, with every
  combination of its options.
* `OrbitSearch` against the literature: it reproduces 19 published circulant Ramsey numbers
  RC(k,l) (Harborth and Krause 2003; Coniglio et al. 2026). For each it finds a circulant
  colouring on RC-1 vertices and proves that none exists on RC, RC+1 and RC+2 vertices.
* Both complete searches against brute force, and the known values R(3,3)=6, R(3,4)=9,
  R(3,5)=14, R(4,4)=18, R(3,3,3)=17 proved from scratch.
* The independent verifier rejects corrupted colourings.

## Usage

```python
from ramsey_zero import solve, verify, to_graph6, graph_of
res = solve([4, 5], 24, time=30)          # colour 0 avoids K4, colour 1 avoids K5
res.status                                # "solved", "proven impossible", "known impossible" or "unsolved"
G = graph_of(res.coloring, 0)             # adjacency of colour 0: omega(G) < 4, alpha(G) < 5
print(to_graph6(G), verify(res.coloring, [4, 5]))
```

* `solve(ks, n, time=60, seed=0, jobs=1, ...)` takes up to 8 colours and `n` up to 512.
  The result has `solved`, `coloring`, `route`, `impossible` and `proof`, `known_impossible`,
  `record` (beats the published bound in the built-in table) and, when unsolved,
  `best_coloring` and `best_score`.
* `climb(ks, n_from, n_to, time_per_n)` solves one size after another and feeds each
  colouring to the next size.
* Useful options, with the same names on the command line: `jobs` (parallel workers, 0 = all
  cores), `routes` (any of `sym,weak,descend,ascend,full`), `spaces` (only symmetric spaces
  whose name matches, e.g. `"circ*"`), `init` (a file to start from, see below),
  `known="warn"` / `--ignore-known`, `exact=False` / `--no-exact`.
* `--init FILE` checks the supplied colourings on `n` vertices and keeps the best starts
  for local search. Valid colourings on `n-1` vertices seed the ascend route, which resumes
  recent exact extensions across time slices and also tries local repair.
  The file can be a certificate, a plain colour matrix (also numbered from 1 with 0
  on the diagonal, as in the ramsey-witnesses files), a graph6 file with one graph per line,
  or a numpy-printed 0/1 matrix (AlphaEvolve's files), optionally gzipped. For graphs, edges
  are colour 0. So published graphs such as McKay's `r46_35some.g6` can be extended directly.
* `compare FILE KNOWN.g6` reports whether the graph of colour 0 (or its complement) is
  isomorphic to a graph in a graph6 file. It needs `pip install networkx`.
* Your runs write certificates to `results/R<ks>_n<n>.txt` (the ones found while testing
  this program are in `certificates/`): one row per vertex, one colour digit
  per edge, with a JSON header (route, time, clique numbers, graph6 for two colours). An
  unsolved run saves its best near-solution as `..._best.txt`; continue from it with `--init`.
* `Surgery(adj, k, free, pool, h, new_vertex=False, seed=0).run(seconds)` is the engine of
  the `surgery` command (see the next section). It returns a `SurgeryResult` with `status`
  ("found", "unsat" or "undecided"), the new graph's `adjacency` and the change in the
  source's labels (`deleted`, `added`, `removed`, `new_neighbours`). It needs python-sat.
* `find_independent_set(adj, j, cand=None, time_limit=None)` and `find_clique(...)`: one set
  of size j or a proof that there is none (`None`), by branch and bound in C.
* Building blocks: `OrbitSearch(space, ks)`, `ExactSearch(ks, n)`, `upper_bound(ks)`,
  `Engine`, and the space constructors `circulant_space`, `cayley_space`, `abelian_group`,
  `metacyclic_group`, `symmetric_catalogue`, `extension_space`, `full_space`.

## Surgery: a (3,k)-graph from a (3,k+1)-graph

Most R(3,k) records for k >= 21 are circulant graphs. A graph with no triangle and no
independent set of size k+1 can be turned into one with no independent set of size k by
deleting a few vertices and rewiring some edges. Done well, the result beats the R(3,k)
record: the R(3,23) witnesses on 139 and 140 vertices in `certificates/` were made this way
from the 150-vertex (3,24) circulant of Coniglio et al., by deleting vertices of the residue
class 0 mod 5 and rewiring the edges inside that class.

`surgery` searches this exactly. You choose the source graph (`--from`: a file, whose
triangle-free colour is used, or `circulant N:d1,d2,...`), the target size (`--n`; the
program deletes the difference), the vertices whose pairs may be rewired (`--free`, for
example `mod 5=0`, `mod 6=0,3`, `ap 7:60` for 0, 7, 14, ... mod N, `0-59` or `all`) and the
vertices that may be deleted (`--pool`, default the free set; `--delete` fixes them).
`--new-vertex` also adds one vertex joined freely to the rest, the step that took the
139-vertex graph to 140.

A SAT solver (python-sat) proposes deletions and edges; the C branch and bound looks for an
independent k-set in the proposal; every set it finds becomes a clause (delete one of its
vertices or join one of its free pairs), shrunk first to the free vertices that really need
changing. The answer is exact: a graph (recounted, verified and saved to `results/` as a
certificate and a `.g6` file, with the change listed in the source's labels), UNSAT (no
choice inside these sets works, so enlarge the free set or the pool), or undecided at the
time limit. `--scan` tries every residue class of the source's order as free set and pool;
`--scan --ap-length L` tries the progressions `ap s:L` for every step s instead, which is the
way to go for a prime order (it has no classes). Each run uses one core: on a desktop, start
several at once with different `--free` sets or `--seed` values.

On the R(3,23) records (2-core cloud VM, one core per run; `C150` stands for
`"circulant 150:5,15,18,24,25,26,32,60,68,70,74"`):

| run | result |
|---|---|
| `--from C150 --n 139 --free "mod 5=0" --delete "0-50:5"` | found in 3 min (the deletion of the published construction) |
| `--from C150 --n 140 --free "mod 5=0"` | found in 4 min; the solver chose the 10 deleted vertices itself (a new graph) |
| `--from certificates/R3-23_n139.g6 --n 140 --free "44-134:5" --new-vertex` | found in 4.5 min: the 139 to 140 step, rewiring the class and adding a vertex with 17 neighbours |
| `--from C150 --n 141 --free "mod 5=0"` | UNSAT in 3 min: no 9 deletions in that class work |
| `--from C150 --n 141 --scan` | mod 3, 6, 10: UNSAT at once; mod 2: undecided after 400 s |
| `--from certificates/R3-23_n140.g6 --n 141 --free "44-134:5,139" --new-vertex`, and the same step from `R3-23_n140_surgery.g6` | undecided after 30 min each (7,326 and 6,037 candidates rejected) |

The 140-vertex graph it found is `certificates/R3-23_n140_surgery.txt` (and `.g6`); the C
recount and the pure-Python verifier both confirm it.

Where to use it: a target is promising when the source allows many more deletions than the
minimum. A vertex-transitive graph with independence number a needs at least N/a deletions
before no independent a-set is left; the two successes above deleted 1.69 and 1.53 times that,
and 141 (1.38) is out of reach of the class 0 mod 5. The best ratios from published graphs:

| target | source graph | delete | ratio |
|---|---|---|---|
| R(3,16) >= 83 | the 92-vertex (3,17) graph (`R(3, 17) >= 93.txt` in google-research's ramsey_number_bounds) | 10 | 1.74 |
| R(3,20) >= 112 | `circulant 121:1,3,9,17,25,27,32,40,46,51` (the R(3,21) record) | 10 | 1.65 |
| R(3,28) >= 182 | `circulant 193:6,8,10,11,29,34,36,38,54,56,57,69,84,96` | 12 | 1.74 |
| R(3,34) >= 240 | `circulant 252:13,14,17,18,20,22,24,29,61,64,72,76,87,95,97,120,123` | 13 | 1.75 |
| R(3,38), R(3,44), R(3,46), R(3,48) | Coniglio et al.'s circulants on 293, 363, 384, 410 vertices | 12 to 19 | 1.56 to 2.22 |

A single residue class, or a run of 22 vertices along an arithmetic progression, was too
small for every new target tried here (R(3,20) to R(3,27)): an independent k-set outside it
survives, and the program reports that at once or after a few seconds. Use larger free sets:
several classes, or an interval such as `0-59`, which for a circulant stands for every
arithmetic progression (relabel by a multiplier). For R(3,20) on 111 vertices, the free set
`0-59` was still undecided after 45 seconds (not blocked), while the classes `mod 11=0,1,2,3,4`
were UNSAT at once. The 92-vertex (3,17) graph is not a circulant, and every residue class
of it was blocked at once, but `0-69` was not. For R(3,28) on 181 vertices from the
193-vertex circulant, the interval `0-69` was UNSAT after 12 minutes (1711 candidates): no
12 deletions inside it work. Larger sets take longer per step, and the final proof that a
graph has no independent k-set grows with the graph (about 1 minute at 140 vertices).

## Status of the problem (11 December 2026)

From Radziszowski's dynamic survey DS1.18 (24 April 2026) and everything posted since that
could be traced to a paper or a public witness file. `ramsey_zero/known.py` holds the same
values with sources; the program uses them only for reporting.

**Two colours**

| | lower | upper | note |
|---|---|---|---|
| R(3,10) | 40 | 41 | upper bound published Nov 2025; a colouring of K_40 would settle R(3,10) = 41 |
| R(3,11), R(3,12) | 47, 53 | 50, 59 | |
| R(3,13) | 61 | 68 | lower bound: AlphaEvolve, 2026 |
| R(3,14), R(3,15), R(3,16) | 67, 74, 82 | 77, 87, 97 | |
| R(3,17) | 93 | 109 | lower bound: Wang, May 2026 (92 had stood since 1994) |
| R(3,18) | 101 | 120 | lower bound: Galyavin, Nov 2026, extending AlphaEvolve's 99-vertex graph |
| R(3,19), R(3,20) | 109, 111 | 132, 145 | R(3,19): a Cayley graph on 108 vertices, James A. Liu, Dec 2026 (survey: 106) |
| R(3,21), R(3,22) | 122, 131 | 157, 171 | |
| R(3,23) | 141 | 185 | 140-vertex graph in `certificates/R3-23_n140.g6` (30 Nov 2026; survey: 139) |
| R(3,24) ... R(3,49) | 151 ... 411 | | circulants, Coniglio et al., Aug 2026; James A. Liu raised R(3,26), R(3,27), R(3,30), R(3,31), R(3,32), R(3,34), R(3,37) and R(3,39) by 1 to 5 (Dec 2026) |
| R(4,6) | 36 | 40 | 37 graphs on 35 vertices known (Exoo 2012), "there could be more" |
| R(4,7), R(4,8), R(4,9) | 49, 59, 73 | 58, 79, 105 | |
| R(4,10), R(4,11), R(4,12) | 92, 102, 128 | 135, 170, 210 | |
| R(4,13) ... R(4,16) | 139, 148, 163, 178 | | AlphaEvolve, Wang and Kuznetsov, 2026 |
| R(4,18) | 212 | | Galyavin, Nov 2026 |
| R(4,20) | 252 | | Yu, Aug 2026 |
| R(5,5) | 43 | 46 | conjectured to be 43 |
| R(5,6), R(5,7), R(5,8) | 59, 80, 101 | 85, 133, 193 | |
| R(5,19), R(5,23) | 421, 611 | | circulants on 420 and 610, James A. Liu, Dec 2026 (survey: 411, 521) |
| R(5,20), R(5,21), R(5,22) | 461, 501, 541 | | five copies of published R(3,17), R(3,18), R(3,19) graphs, `certificates/` (Dec 2026; survey: 424, 441, 492) |
| R(5,25), R(5,26), R(5,27) | 651, 701, 751 | | five copies of R(3,22), R(3,23), R(3,24) graphs, `certificates/` (Dec 2026; not in the survey table) |
| R(5,28) ... R(5,52) | 796 ... 2051 | | five copies of the R(3,25) ... R(3,49) graphs of Coniglio et al. and James A. Liu, `certificates/` (11 Dec 2026; not in the survey table) |
| R(6,6), R(6,7) | 102, 115 | 160, 270 | |
| R(6,8) | 135 | 423 | lower bound: Cremer, Oct 2026 |

**Three or more colours**

| | lower | upper | note |
|---|---|---|---|
| R(3,3,5) | 45 | 57 | |
| R(3,3,6) | 61 | 91 | upper bound: Boza, Mar 2026 |
| R(3,3,7), R(3,3,8) | 85, 103 | | Exoo's linear colourings |
| R(3,3,9) ... R(3,3,15) | 133, 150, 183, 203, 232, 267, 278 | | all but k = 10 raised by circulants (Dauth, Oct 2026) |
| R(3,3,26) | 841 | | Beisel's six copies of the 140-vertex R(3,23) graph, `certificates/` (Dec 2026; survey formula: 637) |
| R(3,4,4), R(3,4,5) | 55, 89 | 77, 157 | upper bound for R(3,4,5): Boza 2026 |
| R(3,4,6) ... R(3,4,9) | 117, 152, 193, 242 | | 193 is just the formula 4 R(4,7) - 3 |
| R(3,5,5), R(3,5,6), R(3,5,7) | 140, 192, 267 | | Courties, Nov 2026, by composing smaller colourings (survey: 139, 181, 241) |
| R(4,5,5) | 241 | | Courties, Nov 2026 |
| R(4,4,4) | 128 | 229 | lower bound from 1982 (cubic residues mod 127); upper: Boza 2026 |
| R(3,3,3,3) | 51 | 62 | lower bound from 1973 |
| R(3,3,3,4), R(3,3,3,5) | 97, 162 | 149, - | the published construction for 162 cannot be reproduced from public data |
| R(3,3,4,4), R(3,3,3,3,3) | 174, 162 | 450, 307 | |

A 2026 preprint claims much lower upper bounds for several three-colour numbers with flag
algebras (Dauth: R(4,4,4) <= 198, R(3,4,4) <= 73, R(3,3,6) <= 86). The program does not use
unrefereed upper bounds, because an upper bound makes it refuse to search.

**What happened in 2026.** Most new lower bounds came from AI-assisted search: AlphaEvolve
(R(3,13), R(3,18), R(4,13) to R(4,20)), coding agents (R(3,17) >= 93, R(6,8) >= 135,
R(8,10) >= 345, R(7,12) >= 420, R(3,18) >= 101, R(4,18) >= 212), exact searches over
circulant colourings (R(3,24) to R(3,49); R(3,3,9) to R(3,3,15)), and compositions of
smaller colourings for three or more colours (Courties: R(3,5,5) >= 140 and others), and copy
constructions that blow up a record graph (five copies of a (3,k)-graph give R(5,k+3) >= 5(R(3,k) - 1) + 1,
see `certificates/copy_constructions.md`). The recipe behind most two-colour records: take the
published record graph, add one vertex, repair by local search. The `ramsey-witnesses`
project (github.com/chrispbsmolen/ramsey-witnesses) re-checks a public witness graph for
every bound in the survey.

## What to try next

Results here come in two kinds. Instant ones come from a symmetric space that contains a
colouring, which the complete search finds in seconds. Results that take hours come from
local search, or from a symmetric space so large that the complete search needs hours to
decide it. The targets below are where one of the two has a real chance and the literature
has a gap. The numbers come from 2 to 10 minute runs on a 2-core VM; a desktop with
`--jobs 0` and hours per target goes much further.

**Contributions available now**

* **R(5,20) >= 461, R(5,21) >= 501, R(5,22) >= 541, R(5,25) >= 651, R(5,26) >= 701 and
  R(5,27) >= 751.** `certificates/R5-*.g6` are five-copy lifts of published (3,k)-graphs: a
  pentagon in each fiber, all 25 edges for an edge of the base, a shifted matching otherwise.
  They have no K5 and independence number alpha + 3, so R(5,k+3) >= 5(R(3,k) - 1) + 1. The
  first three beat entries of the survey's main table (424, 441, 492) and the best values
  posted since (441, 449, 507). R(5,22) >= 541 (`R5-22_n540.g6`, 11 Dec 2026) lifts James A.
  Liu's 108-vertex R(3,19) graph and replaces the 525-vertex lift. Proofs, sources and the
  checks are in `certificates/copy_constructions.md`; `python certificates/check_copies.py`
  repeats them.
* **R(5,28) >= 796 up to R(5,52) >= 2051.** The same lift of the R(3,25) ... R(3,49) graphs
  of Coniglio et al. (circulants) and James A. Liu (Cayley graphs), 795 to 2050 vertices,
  25 certificates in `certificates/`. The survey has no table entries this far out; each
  value is 38 to 386 above the best one derivable from published bounds. The independence
  number of a base this large needs a symmetry-reduced search (`certificates/alpha_proofs.py`);
  see `copy_constructions.md` for which bases it finished here and which rest on the check
  published with the graph.
* **R(3,3,26) >= 841.** `certificates/R3-3-26_n840.g6` (three graph6 lines: red, white, blue)
  is Beisel's six-copy construction (2026 draft, Theorem 1) applied to the 140-vertex R(3,23)
  graph; the survey's formula gives 637, and the same construction gives 829 from the survey's
  R(3,23) >= 139.
* **R(3,23) >= 141.** `certificates/R3-23_n140.g6` is a graph on 140 vertices with no
  triangle and no independent set of 23 vertices, two more than the survey's 139. It extends
  `certificates/R3-23_n139.g6` (R(3,23) >= 140), which was built from the 150-vertex R(3,24)
  certificate of Coniglio et al. by deleting 11 vertices and changing 9 edges; the 140-vertex
  graph changes 8 more edges and adds a vertex with 21 neighbours. Details are in the two
  `.txt` certificates. Both graphs pass RamseyZero's C counter, its pure-Python verifier and
  the ramsey-witnesses checker.
* **R(3,23) >= 139 now has a public witness**, accepted by the ramsey-witnesses project on
  22 Nov 2026 (issue #1). Before, no graph for this survey bound was public. This program finds one in
  about 2 minutes with two workers: a circulant on 138 vertices,
  `certificates/R3-23_n138.txt` (graph6: `certificates/R3-23_n138.g6`), checked by the C
  recount, the independent verifier and networkx.
* **Is your (4,6,35) graph new?** Only 37 are known (Exoo 2012), and McKay's Ramsey graph
  page says "there could be more". Download `r46_35some.g6` there and run
  `python -m ramsey_zero compare results/R4-6_n35.txt r46_35some.g6`.

**Best chances of a new lower bound: surgery** on the targets in the table of the Surgery
section above, for example

```bash
python -m ramsey_zero surgery 3 23 --from certificates/R3-23_n140.g6 --n 141 --free "44-134:5,139" --new-vertex --time 86400
python -m ramsey_zero surgery 3 16 --from "R(3, 17) >= 93.txt" --n 82 --free "0-69" --time 86400
python -m ramsey_zero surgery 3 20 --from "circulant 121:1,3,9,17,25,27,32,40,46,51" --n 111 --free "0-59" --time 86400
python -m ramsey_zero surgery 3 28 --from "circulant 193:6,8,10,11,29,34,36,38,54,56,57,69,84,96" --n 181 --scan --ap-length 90 --time 3600
```

**Week-long runs that went nowhere (Nov 2026, 7 days each on a desktop):** the circulants on
131 vertices for R(3,22) (two of three spaces proven empty, the plain circulant space still
undecided), R(6,6) on 102 from the 101-vertex record (stuck at 1400 violations, reached in
the first minutes), R(3,5,5) on 140 by extending the 139-vertex record (stuck at 20.4), and
R(3,23) on 139 (superseded: 140 vertices are known). The ascend route cannot count the
violations of (3,23) colourings on 141 vertices within a time slice, so it does not help at
that size.

Other options, with lower odds:

| target | why | command |
|---|---|---|
| R(3,17) on 93 | the record 93 rests on one graph, found by AI agents in May 2026; extending it by a vertex is the recipe behind most 2026 records, but a 12-minute test stalled at 3763 | `solve 3 17 --n 93 --init "R(3, 17) >= 93.txt" --routes ascend,full --time 86400 --jobs 0` |
| R(4,6) on 36 from every known 35-vertex graph | the same recipe, started from all 37 published graphs plus yours | `solve 4 6 --n 36 --init r46_35some.g6 --time 86400 --jobs 0` |
| R(3,3,6) on 60, then 61 | reaches 59 in seconds. The record 61 comes from a 2015 paper whose three-colour bounds were mostly derived from two-colour graphs; a direct circulant search beat that paper's R(3,3,k) bounds for k = 11 to 15 in October 2026 | `climb 3 3 6 --from 59 --to 62 --time-per-n 86400 --jobs 0` |

**Famous open cases (long shots).** R(3,10) on 40 would settle R(3,10) = 41; also R(4,6)
on 36, R(3,3,3,3) on 51, R(3,3,5) on 45 and R(3,4,4) on 55. In 2-minute runs most of their
symmetric spaces were proven empty within seconds (22 of 30 for R(3,10), 15 of 16 for
R(3,3,3,3)), and local search stayed 12 to 31 violations short. Decades of work have gone
into each, so leave `climb` running past your current results, but expect nothing.
**Skip R(5,5) on 43**: local search gets within 2 violations in 2 minutes, a well-known
trap. McKay and Radziszowski's evidence points to R(5,5) = 43.

**Records not matched yet (benchmarks, hours each).** R(3,11) on 46, R(3,12) on 52, R(4,8)
and R(5,6) on 58, R(5,7) on 79, and the multicolour records the solver approaches in seconds:
R(3,3,7) on 84 (reaches 80), R(3,3,8) on 102 (98), R(3,4,5) on 88 (81), R(3,4,6) on 116
(104), R(3,3,3,4) on 96 (86) and R(3,5,5) on 138 (121).

**Tested, not promising here.** Multicolour bounds that come only from a formula (R(3,4,8)
>= 193; R(3,5,7) was such a case until Courties raised it to 267) or from 2015 two-colour constructions (R(3,4,7) >= 152, R(3,4,9)
>= 242, R(3,3,10) >= 150, R(3,3,16) >= 291): the solver stalls 20 to 35 vertices below
them. Exoo-style linear colourings (colour depends only on j - i): a quick prototype stalled
below the circulants, so it is not included.

## Limits

* **No new bound from the searches reported here.** Everything they found matches the
  literature; their one new contribution is a public witness for R(3,23) >= 139. The R(3,23)
  witnesses on 139 and 140 vertices in `certificates/` were obtained by editing published
  graphs (see their certificates); `surgery` now reproduces that kind of edit, but has not
  gone beyond 140 vertices for R(3,23). The R(5,k) and R(3,3,26) certificates come from copy
  constructions, not from the search.
* **Large certificates are checked through their construction.** The C core handles at most
  512 vertices, and counting independent sets of 20 or more vertices in graphs this large is
  out of reach anyway, so `verify` cannot check the copy-construction certificates (460 to 2050
  vertices). `certificates/check_copies.py` checks them instead. The unmatched records above have no colouring in any
  of the symmetric spaces the catalogue could decide, and local search stalls a few
  violations short on the closest ones.
* **Breadth costs time.** A winning space usually needs about a second of search of its
  own, but it shares the clock with 10 to 30 other spaces and the local-search arms, so the
  wall-clock time is 10 to 30 times that. `--jobs` adds workers; `--spaces "circ*"` narrows
  the symmetric tier when you already suspect a family.
* **Parallel speed-up is measured on 2 cores only**: R(3,3,3,3) on 50 vertices had a median
  of 7.4 s with two workers against 8.5 s with one (5 seeds), R(4,7) on 48 had 2.2 s
  against 2.7 s. More cores should help more, since the workers use different random
  seeds, but that is untested here.
* **Large k is hard for local search.** For targets like (3,19) a colouring that is still
  bad can hold billions of forbidden cliques, so exact counting is slow and the local tier
  contributes little; the complete search carries those targets.
* **Proofs stay small.** The full-space complete search settles cases up to about 17
  vertices. R(3,6) = 18 and beyond are taken from the literature table, not re-proved.
* Sizes: up to 8 colours and 512 vertices.

The program prints `NEW LOWER BOUND?` if it ever beats its table; check such a result
against the current literature before claiming it. "What to try next" above lists targets.
