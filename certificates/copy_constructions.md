# Copy constructions: R(5,k) and R(3,3,26)

These certificates are not found by search. Each one replaces every vertex of a published
triangle-free graph by a few copies and wires the copies by a fixed rule. Run
`python certificates/check_copies.py` to rebuild all of them from their base graphs and check
them (about 10 minutes; `--quick` skips the K5 counts). RamseyZero's `verify` command cannot
check these: its C counter stops at 512 vertices, and counting independent sets this large is
out of reach anyway.

| File | Bound | Vertices | Edges | Base graph | Best public bound before (10 Dec 2026) |
|---|---|---|---|---|---|
| `R5-20_n460.g6` | R(5,20) >= 461 | 460 | 35,850 | `bases/R3-17_n92.g6` | 441 (James A. Liu); survey 424 |
| `R5-21_n500.g6` | R(5,21) >= 501 | 500 | 41,750 | `bases/R3-18_n100.g6` | 449 (James A. Liu); survey 441 |
| `R5-22_n525.g6` | R(5,22) >= 526 | 525 | 46,725 | `R3-19_n105.txt` | 507 (James A. Liu); survey 492. Superseded by the next row |
| `R5-22_n540.g6` | R(5,22) >= 541 | 540 | 47,790 | `bases/R3-19_n108.g6` | 526 (the row above, 11 Dec 2026); 507 (James A. Liu); survey 492 |
| `R5-25_n650.g6` | R(5,25) >= 651 | 650 | 69,875 | `bases/R3-22_n130.g6` | 632 (James A. Liu); not in the survey table |
| `R5-26_n700.g6` | R(5,26) >= 701 | 700 | 78,470 | `R3-23_n140.g6` | 639 (632 + 7); not in the survey table |
| `R5-26_n700_surgery.g6` | R(5,26) >= 701 | 700 | 78,450 | `R3-23_n140_surgery.g6` | the same |
| `R5-27_n750.g6` | R(5,27) >= 751 | 750 | 89,625 | `bases/R3-24_n150.g6` | 661 (4 x 166 - 3 by 2.3(i), with James A. Liu's R(3,26) >= 166); not in the survey table |
| `R3-3-26_n840.g6` | R(3,3,26) >= 841 | 840 | 52,416 / 50,904 / 249,060 | `R3-23_n140.g6` | 637 listed (survey 6.2(g)); 829 by Beisel's theorem with R(3,23) >= 139 |
| `R3-3-26_n840_surgery.g6` | R(3,3,26) >= 841 | 840 | 52,380 / 50,910 / 249,090 | `R3-23_n140_surgery.g6` | the same |

"Before" is the largest value in Radziszowski's survey DS1.18 (24 April 2026), in
jamesal1/ramsey_records (10 December 2026), 8rulerstar/ramsey-lower-bounds, Quantavane's
records and the Ramsey Witnesses register, or derived from them by the survey's general
inequalities: 2.3(i) R(5,l) >= 4R(3,l-1) - 3, and R(k,l) >= R(k,l-1) + 2k - 3 and
R(k,s+t-1) >= R(k,s) + R(k,t) - 1. This is not a claim of priority: check the current
literature before citing a value.

## Five copies: R(5,k+3) >= 5(R(3,k) - 1) + 1

Take a triangle-free graph G on vertices 0, ..., n-1 with independence number a >= 3. The graph
H has the vertices 5x+i (x in G, i in Z5) and the edges

* inside a fiber: 5x+i ~ 5x+j when j - i = +-2 (mod 5), a pentagon;
* for an edge xy of G: all 25 pairs between the two fibers;
* for x < y not adjacent in G: 5x+i ~ 5y+(i+1 mod 5), a shifted matching.

**H has no K5.** The pentagon has no triangle, so a clique meets a fiber at most twice. If it
meets fiber x twice, every other vertex of the clique lies in a fiber joined to x by an edge of
G, because one matching edge cannot reach both vertices of the pair. These fibers are pairwise
non-adjacent in G, which has no triangle, so a second doubled fiber is impossible, and three
single vertices in fibers y1 < y2 < y3 would need labels l2 = l1 + 1, l3 = l2 + 1 and
l3 = l1 + 1. If the clique meets five distinct fibers, its edges coming from G and its matching
edges both form triangle-free graphs on five points, so both are pentagons. Around the matching
pentagon the label changes by +1 at each ascent in the vertex order and by -1 at each descent;
both occur, so the total is +-1 or +-3, never 0 mod 5.

**H has independence number a + 3.** An independent set projects onto an independent set of
G. A fiber gives at most two vertices, and two vertices of a fiber form a pair {s, s+1}. Pairs
at fibers x < y need s_y - s_x in {3, 4} (mod 5), and no four starts satisfy this pairwise, so
at most three fibers are doubled: the size is at most a + 3. For equality, on an independent
a-set of G take the pairs {0,1}, {4,0}, {3,4} on its first three vertices and the label 3 on
the rest.

The construction was first used for the R(5,26) >= 701 certificates, made from the two
140-vertex R(3,23) graphs of this repository. Applied to other published (3,k)-graphs it gives
the other five-copy rows of the table. `R5-22_n540.g6` (11 December 2026) applies it to James
A. Liu's 108-vertex R(3,19) graph.

## Six copies: R(3,3,k+3) >= 6(R(3,k) - 1) + 1

This is the six-copy case of Theorem 1 in C. J. Beisel, "New Lower Bounds for Multicolor
Ramsey Numbers from Copy Constructions, Structured Search and Crossover" (draft, 2026,
https://www.ramseygraphs.org/pdf/1/beisel-2026-multicolor-lower-bounds.pdf). Vertex 6x+i is
copy i of x, in half i // 3 at position i % 3. Inside a fiber the two halves are joined in
white and each half is a blue triangle. An edge xy of G gives red between the fibers. For
x < y not adjacent: white when the halves agree and position(y) - position(x) = 1 (mod 3),
blue otherwise. Each `R3-3-26_n840*.g6` file holds three graph6 lines: red, white, blue.

Red is a blow-up of G and has no triangle. White has no triangle: inside a fiber it is
bipartite, it never joins different halves of different fibers, and three fibers would need
positions p+1, p+2 and p+1. A blue clique projects onto an independent set of G and uses one
half per fiber. Within the fibers using the same half, a fiber alone gives at most 3 vertices,
and two or more fibers give at most one extra vertex between them (their position sets R must
have R_x + 1 disjoint from R_y, so |R_x| + |R_y| <= 3). With 22 fibers the largest blue clique
therefore has 22 + 2 + 1 = 25 vertices.

## Checks

For every certificate (10 December 2026): the base graph has no triangle and its independence
number was found exactly by a complete search; the certificate equals the rebuild from its
base (two independent implementations); a K5 search over all K4s found none, and a second
count (triangles inside the common neighbourhood of every edge) gave 0; for the three-colour
files, the colours partition the pairs and red and white have no triangle; an explicit
independent set or blue clique of size a + 3 is present; the counting lemmas were checked by
brute force over all label patterns, and the five-copy statement also exactly on 120 random
triangle-free graphs of 3 to 20 vertices. `R5-22_n540.g6` had the same checks on 11 December
2026: its base equals Liu's published file byte for byte, and its independence number 18 was
found by RamseyZero's search and again by igraph's Cliquer on the complement; the K5 search
met 2,301,910 K4s, as many as the second count.

## Base graphs

| File | Source | Licence |
|---|---|---|
| `bases/R3-17_n92.g6` | Nagda, Raghavan and Thakurta (AlphaEvolve), arXiv:2603.09172: `R(3, 17) >= 93.txt` in google-research's ramsey_number_bounds | CC BY 4.0 |
| `bases/R3-18_n100.g6` | Rustem Galyavin, Zenodo, 16 November 2026 (accepted by the Ramsey Witnesses register) | CC BY 4.0 |
| `R3-19_n105.txt` | RamseyZero | MIT |
| `bases/R3-19_n108.g6` | James A. Liu, "New lower bounds for small Ramsey numbers" (dataset), github.com/jamesal1/ramsey_records: `graphs/K3_K19_n108.g6` at commit 5ea9f99, unchanged; a 17-regular Cayley graph on SmallGroup(108,3), R(3,19) >= 109 | Apache-2.0, text in `bases/LICENSE-Apache-2.0.txt`. `R5-22_n540.g6` is derived from it by the five-copy construction |
| `bases/R3-22_n130.g6` | circulant on Z130 with S = {2,12,13,16,20,30,34,38,39,44,65}: Wu, Su, Luo and Xu, Electron. J. Combin. 17 (2010) N25 | published construction |
| `R3-23_n140.g6`, `R3-23_n140_surgery.g6` | RamseyZero | MIT |
| `bases/R3-24_n150.g6` | circulant on Z150 with distances {5,15,18,24,25,26,32,60,68,70,74}: Coniglio et al., arXiv:2608.18769, Table 7 | published construction |

## SHA-256

```
895b9049d6bc4964abd5646e01331bb371b8bd38de729a43e62e391028562586  R5-20_n460.g6
2ac6607d19a1320a8124fb93165475b8f08529832c04b09a21e5d0f09b845a3e  R5-21_n500.g6
01964b3b3874e0bf9f1eafbcc3ba0944fa409e73a0f6ad65f50d8721021cea26  R5-22_n525.g6
cf8e0b3b3366ead62fccd1dd9255b81d2c7aa1754465a152911367e340e39dd6  R5-22_n540.g6
03e1e5ae20bd1f71004e3be8b170ce7ca1f3386b8ba44ab88598e91e027a3c46  R5-25_n650.g6
16ce3934b3c1fe4dfa54f0731593f32366b79fa77184e238ffd40db27b02e263  R5-26_n700.g6
ced05572e5ea9c5d62eccf47840c5038308953e240f02633080c9892c89eb3bd  R5-26_n700_surgery.g6
d287ff4b1fcf4f7ee173847d0eac07951dbf49144601cece044ade1d7f70021a  R5-27_n750.g6
157b68ff514af8f50472b03925551746784171a5c7f78d334f81349ceb772b17  R3-3-26_n840.g6
01c8c1ba45156f81b98341e92466ee44e8d0f738a37aa26c353f4116792733ac  R3-3-26_n840_surgery.g6
```
