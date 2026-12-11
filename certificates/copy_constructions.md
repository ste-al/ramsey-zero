# Copy constructions: R(5,k) and R(3,3,26)

These certificates are not found by search. Each one replaces every vertex of a published
triangle-free graph by a few copies and wires the copies by a fixed rule. Run
`python certificates/check_copies.py` to rebuild all of them from their base graphs and check
them (about 20 minutes; `--quick` skips the K5 counts, `--all-proofs` also repeats the long
proofs for the large bases, see below). RamseyZero's `verify` command cannot check these: its C
counter stops at 512 vertices, and counting independent sets this large is out of reach anyway.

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

## R(5,28) ... R(5,52) (11 December 2026)

The same five-copy construction applied to the R(3,k) graphs for 25 <= k <= 49, taking for each
k the larger of the circulant of Coniglio, Furini, Ljubic, San Segundo, Thuerauf and Traversi
(arXiv:2608.18769) and the Cayley graph of James A. Liu (jamesal1/ramsey_records, December
2026). The survey's table of R(5,l) ends at l = 23. "Before" is the best value derivable from
published bounds with the survey's general results, 2.3(i) R(5,l) >= 4R(3,l-1) - 3 with the
current R(3,l-1), R(5,l) >= R(5,l-1) + 7 and 2.3(h) R(5,s+t-1) >= R(5,s) + R(5,t) + 2, and
from 8rulerstar's twelve-copy values R(5,37) >= 1093 and R(5,45) >= 1525 (their theorem D12).
For R(3,50) and R(3,51), which have no published value, R(3,l) >= R(3,l-1) + 3 is used.

| File | Bound | Edges | Base graph | Best bound before | Base alpha proved here |
|---|---|---|---|---|---|
| `R5-28_n795.g6` | R(5,28) >= 796 | 101,760 | `bases/R3-25_n159.g6` (Coniglio et al.) | 758 (R(5,27) >= 751 plus 7) | yes, 4 s |
| `R5-29_n825.g6` | R(5,29) >= 826 | 104,775 | `bases/R3-26_n165.g6` (Liu) | 765 (R(5,27) >= 751 plus 7 for each step) | yes, 54 s |
| `R5-30_n880.g6` | R(5,30) >= 881 | 123,640 | `bases/R3-27_n176.g6` (Liu) | 773 (2.3(i), 4 R(3,29) - 3 = 4 x 194 - 3) | yes, 7 s |
| `R5-31_n900.g6` | R(5,31) >= 901 | 130,050 | `bases/R3-28_n180.g6` (Coniglio et al.) | 801 (2.3(i), 4 R(3,30) - 3 = 4 x 201 - 3) | yes, 13 s |
| `R5-32_n965.g6` | R(5,32) >= 966 | 147,645 | `bases/R3-29_n193.g6` (Coniglio et al.) | 841 (2.3(i), 4 R(3,31) - 3 = 4 x 211 - 3) | yes, 29 s |
| `R5-33_n1000.g6` | R(5,33) >= 1001 | 158,500 | `bases/R3-30_n200.g6` (Liu) | 881 (2.3(i), 4 R(3,32) - 3 = 4 x 221 - 3) | yes, 18 s |
| `R5-34_n1050.g6` | R(5,34) >= 1051 | 173,775 | `bases/R3-31_n210.g6` (Liu) | 917 (2.3(i), 4 R(3,33) - 3 = 4 x 230 - 3) | yes, 33 s |
| `R5-35_n1100.g6` | R(5,35) >= 1101 | 189,750 | `bases/R3-32_n220.g6` (Liu) | 961 (2.3(i), 4 R(3,34) - 3 = 4 x 241 - 3) | yes, 80 s |
| `R5-36_n1145.g6` | R(5,36) >= 1146 | 204,955 | `bases/R3-33_n229.g6` (Coniglio et al.) | 1009 (2.3(i), 4 R(3,35) - 3 = 4 x 253 - 3) | yes, 4 min |
| `R5-37_n1200.g6` | R(5,37) >= 1201 | 223,800 | `bases/R3-34_n240.g6` (Liu) | 1093 (D12, 8rulerstar) | yes, 3 min |
| `R5-38_n1260.g6` | R(5,38) >= 1261 | 245,070 | `bases/R3-35_n252.g6` (Coniglio et al.) | 1100 (R(5,37) >= 1093 plus 7) | yes, 15 min |
| `R5-39_n1300.g6` | R(5,39) >= 1301 | 260,650 | `bases/R3-36_n260.g6` (Coniglio et al.) | 1121 (2.3(i), 4 R(3,38) - 3 = 4 x 281 - 3) | yes, 13 min |
| `R5-40_n1360.g6` | R(5,40) >= 1361 | 283,560 | `bases/R3-37_n272.g6` (Liu) | 1177 (2.3(i), 4 R(3,39) - 3 = 4 x 295 - 3) | yes, 27 min |
| `R5-41_n1400.g6` | R(5,41) >= 1401 | 300,300 | `bases/R3-38_n280.g6` (Coniglio et al.) | 1217 (2.3(i), 4 R(3,40) - 3 = 4 x 305 - 3) | no |
| `R5-42_n1470.g6` | R(5,42) >= 1471 | 328,545 | `bases/R3-39_n294.g6` (Liu) | 1265 (2.3(i), 4 R(3,41) - 3 = 4 x 317 - 3) | no |
| `R5-43_n1520.g6` | R(5,43) >= 1521 | 350,360 | `bases/R3-40_n304.g6` (Coniglio et al.) | 1305 (2.3(i), 4 R(3,42) - 3 = 4 x 327 - 3) | no |
| `R5-44_n1580.g6` | R(5,44) >= 1581 | 376,830 | `bases/R3-41_n316.g6` (Coniglio et al.) | 1357 (2.3(i), 4 R(3,43) - 3 = 4 x 340 - 3) | no |
| `R5-45_n1630.g6` | R(5,45) >= 1631 | 400,165 | `bases/R3-42_n326.g6` (Coniglio et al.) | 1525 (D12, 8rulerstar) | no |
| `R5-46_n1695.g6` | R(5,46) >= 1696 | 430,530 | `bases/R3-43_n339.g6` (Coniglio et al.) | 1532 (R(5,45) >= 1525 plus 7) | no |
| `R5-47_n1735.g6` | R(5,47) >= 1736 | 447,630 | `bases/R3-44_n347.g6` (Coniglio et al.) | 1539 (R(5,45) >= 1525 plus 7 for each step) | no |
| `R5-48_n1815.g6` | R(5,48) >= 1816 | 490,050 | `bases/R3-45_n363.g6` (Coniglio et al.) | 1546 (R(5,45) >= 1525 plus 7 for each step) | no |
| `R5-49_n1850.g6` | R(5,49) >= 1851 | 509,675 | `bases/R3-46_n370.g6` (Coniglio et al.) | 1570 (2.3(h), R(5,45) + R(5,5) + 2 = 1525 + 43 + 2) | no |
| `R5-50_n1920.g6` | R(5,50) >= 1921 | 546,240 | `bases/R3-47_n384.g6` (Coniglio et al.) | 1641 (2.3(i), 4 R(3,49) - 3 = 4 x 411 - 3) | no |
| `R5-51_n1950.g6` | R(5,51) >= 1951 | 564,525 | `bases/R3-48_n390.g6` (Coniglio et al.) | 1653 (2.3(i), 4 R(3,50) - 3 = 4 x 414 - 3) | no |
| `R5-52_n2050.g6` | R(5,52) >= 2051 | 618,075 | `bases/R3-49_n410.g6` (Coniglio et al.) | 1665 (2.3(i), 4 R(3,51) - 3 = 4 x 417 - 3) | no |

**The independence numbers of these bases.** A plain complete search cannot settle them at
this size; Coniglio et al. report that their CliSAT checks of the largest graphs took several
days. `check_copies.py` proves them with the symmetry-reduced searches in `alpha_proofs.py`,
which use that every base is vertex-transitive: the circulants through their translations and
multipliers, Liu's graphs through automorphism generators stored in `bases/bases.json` (each
one is checked to be an automorphism). Every subproblem is answered by RamseyZero's complete
search, so a run that finds nothing is a proof. The times above are from one core of a shared
2-core cloud machine; by default `check_copies.py` repeats only the proofs that took at most 5
minutes. Where the table says "no", the search did not finish here, and the independence
number rests on the exact check published with the graph: CliSAT for the circulants (the
Ramsey Witnesses register re-checked them up to R(3,32)), `check_kj.py` with automorphism
orbits for Liu's graphs. `python certificates/check_copies.py --all-proofs` tries them.
`bases/bases.json` also lists an independent (k-1)-set of each base, from which the independent
(k+2)-set of the certificate is built.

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

The 25 certificates for R(5,28) ... R(5,52) had the same checks on 11 December 2026, except for
the independence numbers of the bases discussed above: both rebuilds are identical, the
exhaustive K5 search met 9,594,855 to 231,284,075 K4s and found no K5, the second count gave 0,
and the independent (k+2)-sets are present. Liu's eight graphs equal his published files byte
for byte. The two searches in `alpha_proofs.py` agreed with a plain complete search on
441 cases with random circulants (half of them with distance sets made of multiplier orbits; both searches) and 392 cases with Cayley graphs of dihedral groups of order 12 to 42 and of Z_p x| Z_q of order 21 to 57, each graph at k = alpha and k = alpha + 1, and the circulant search also on the extremal circulant (3,k)-graphs of Coniglio et al. for k <= 24.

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
| `bases/R3-k_n*.g6` for k = 25, 28, 29, 33, 35, 36, 38 and 40 ... 49 | circulants of Coniglio et al., arXiv:2608.18769, Table 7, built here from the published distance sets (listed in `bases/bases.json`) | published construction; the authors' own certificate files are CC BY-NC-SA 4.0 and none of them is copied here |
| `bases/R3-k_n*.g6` for k = 26, 27, 30, 31, 32, 34, 37 and 39 | James A. Liu, github.com/jamesal1/ramsey_records at commit 5ea9f99: `graphs/K3_K<k>_n<n>.g6`, unchanged; Cayley graphs on groups of order n | Apache-2.0, text in `bases/LICENSE-Apache-2.0.txt`. The certificates made from them are derived from them by the five-copy construction |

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
0f45e3d9a3a38c890ab86a3b12f09a7a7a4364bd7a5faa8c2957e4131ce56222  R5-28_n795.g6
c022a4037bb03bfb602b5991e9c6aee518c194edf6c5aab30df060d637494716  R5-29_n825.g6
c599770e7eb2fcda5b4c41e840ba7818bba8b0e78d99c968fadafdbe4a5bc306  R5-30_n880.g6
b5a0b88cbec8a42f6aa14c13906456c5b60728fa0e5e9f92e132caca50e5f93f  R5-31_n900.g6
06a5d68d29248bb0791987700207166ffeeb45f4f638d638464b49368ea95bda  R5-32_n965.g6
593182ad06908597969c7260c1506f5aa5e3a7d93a8a2b39ed28f6e9fdb97016  R5-33_n1000.g6
4495202d0b304d7f894a13f1299073c1cd589df70857ffe462cf03c94e5c4c81  R5-34_n1050.g6
eababe1ff51e6f004347957c7c135d93a284384113a0234f2018e8a8fb228a15  R5-35_n1100.g6
434a70bae3190b4428e88841ca691a48a543ed8719700a305ba28f493d6b2622  R5-36_n1145.g6
631dc04d3f4ae2fb73d294d144ed5e235da8293b9ffea4402d09ac663885b80c  R5-37_n1200.g6
9612a151e689ad3080803751368f141d49710e4a1bcc99bab668207b4e3e7836  R5-38_n1260.g6
77d5dbffe579c6c92355a51527d0488490dcc82ed0523ac31026c29d574486cc  R5-39_n1300.g6
bd853c60beebc0b213cecb31bcca7a79a1ad3a413d8c0f5293d1103fa6a0d46d  R5-40_n1360.g6
762f0654970c5982464cbbb41673c96000e8b4f6131ecc9791afecf28d87f970  R5-41_n1400.g6
a911c13e006380534378d3967eae59f9598eaf9c0e53ae5cbe3a25aa24ad05ec  R5-42_n1470.g6
800aeed2d7eff70c6265c9810eef702cc796ba9c67abfa152fe9e8cac546d798  R5-43_n1520.g6
47112c5e1a1db355defca296ffc33aec1692e6bf34636fda708b507adfea7b1e  R5-44_n1580.g6
c10681d6ed9123b8a233b3d1db75e2346b5cddac3fc21c4f85e750539b54c0af  R5-45_n1630.g6
29b3d61fca1906739b406c22a77bdb54289632ce22b8d0c2f48bd5013d09afe6  R5-46_n1695.g6
712fe80246c543d2e1d6e4c4633589c0fd8c8886040cbd404325f2f5aa5a023a  R5-47_n1735.g6
f650760c133c1358b0ac6dc7bc926c150a1ade180cbdc8fa3304d918c2c6dd2d  R5-48_n1815.g6
743f9b05afc280cebb30f632bc8da15510ed3ad13d2db084f5333685c5c0deb5  R5-49_n1850.g6
38a2b83bd51c99b3a7d1a53775765bc44248f4a8f57af5cb572f474b409dd190  R5-50_n1920.g6
5695bb35ccb3023f7ba46a6824fbb3d64e4cf55f0566a8d1f5ad7b6b737f951f  R5-51_n1950.g6
fb2ecbe3bbe6258df7d0e00330ab29e19caaa4e3a7f3943a21e127dfbb787cbb  R5-52_n2050.g6
```
