# Erdős #426 — lower bound f(10) ≥ 773213

**Finite partial result only.** Erdős problem #426 (prize $25 for a
disproof) asked whether some graph on n vertices has
≫ 2^(n choose 2)/n! distinct unique subgraphs. It was answered **no**
by Bradač and Christoph, *Unique subgraphs are rare*
(arXiv:2410.16233, 2024). Nothing here reproves or improves that, and
nothing here is prize-eligible. This package gives an explicit finite
lower bound for n = 10, improving on Balsa's 251277 (below) but **not**
the best known: Bitmatico (row mehxme, Zenodo
10.5281/zenodo.25730501) already gives f(10) ≥ 900,196 with another
29-edge graph (887,225 in the ≥19-edge measure used below), so the
bound 773,213 proved here is not the current record.

## Definitions

A subgraph of G is a vertex subset S together with a subset of the
edges of G inside S (not necessarily induced). A type H (isomorphism
class of graphs on at most n vertices) is *unique* in G if exactly one
subgraph of G is isomorphic to H. f(n) is the maximum, over all graphs
G on n vertices, of the number of unique types in G. **The empty graph
(0 vertices) is counted**; subtract 1 under the convention that
excludes it. This is the convention of David Balsa's submission
`cacjbq` (VERIFIED 2026-12-28), which computed f(n) exactly for
n ≤ 8 (2, 3, 4, 7, 11, 34, 133, 1164), f(9) ≥ 20254, and gave a
10-vertex graph whose reviewer computed 251276 unique spanning types,
hence f(10) ≥ 251277.

## Result

Let G be the 29-edge graph on 10 vertices with edge mask
**32834944354038** (bit t = edge (i,j), i<j, lexicographic order;
graph6 `I]E\^nRVW`; degrees 6,5,4,7,4,6,6,8,6,6). Then:

- Exactly **773212** isomorphism types of spanning subgraphs of G
  with at least 19 edges occur exactly once in G, by edge count:
  19:8828, 20:46140, 21:160849, 22:265882, 23:193190, 24:75546,
  25:19031, 26:3320, 27:396, 28:29, 29:1.
  (36519556 such subgraphs, 3852533 types in total.)
- A type with k edges can only occur as a subgraph with k edges, so
  each of these types occurs exactly once among **all** subgraphs
  of G. Adding the empty graph:

  **f(10) ≥ 773212 + 1 = 773213**

  This is a lower bound only. The exact unique-type count of G is
  larger: unique types with fewer than 19 edges or on fewer than
  10 vertices are not counted here.

The graph was found by random search over 29-edge graphs, scoring by
the exact dense unique-type count above; denser hosts (26–30 edges)
give far more unique types than the 25-edge graph of `cacjbq`.

## Verification

```
gcc -O3 -o verify426 verify426.c
./verify426            # about 70 s, single thread, prints PASS
python3 verify426.py   # about 1 s, independent check, prints PASS
```

`verify426.c` computes canonical forms by colour refinement plus
branching on the smallest non-singleton colour cell, minimising the
45-bit adjacency encoding, and counts singleton canonical forms among
all spanning subgraphs with ≥ 19 edges (Gray-code walk over edge
subsets, radix sort). Controls: canonical form invariant under 200
random relabellings; Balsa's 10-vertex graph (mask 6132967534972) has
exactly 248580 unique spanning types with ≥ 16 edges, consistent with
the reviewer's 251276 unique spanning types in total for that graph.

`verify426.py` (stdlib only) implements canonical forms independently
(exact signature refinement, no hashing), validates them against
brute-force isomorphism over all permutations for n = 7 and n = 8,
checks that its canonical forms induce the same equivalence relation
as the C program's on 50 fixed dense subgraphs of G
(`./verify426 sample`), and checks the graph data and arithmetic.

## Prior work / credit

- David Balsa, submission `cacjbq` (VERIFIED 2026-12-28) and repository
  `davidbp87-droid/erdos-426-unique-subgraphs-exact-n8`: exact f(n)
  for n ≤ 8, f(9) ≥ 20254, and the 25-edge 10-vertex graph; the
  reviewer of that submission computed its 251276 unique spanning
  types, i.e. f(10) ≥ 251277, the bound improved here.
- Bradač and Christoph (2024), arXiv:2410.16233: the asymptotic
  question is settled (answer no).
- **Bitmatico** (row mehxme, Zenodo 10.5281/zenodo.25730501) gives
  f(10) ≥ 900,196 with another 29-edge graph (887,225 unique spanning
  types with at least 19 edges, in the measure used here). That is
  the best bound known to us and it supersedes the 773,213 below;
  our verified count for our own graph stands as stated, but no
  priority or record claim is made for it.
- Searches on 2026-12-29 (erdosproblemaday.com #426 submissions, web,
  GitHub repositories for "erdos-426" / "erdos 426 unique subgraphs")
  located no finite f(10) bound beyond 251277 at that time; the only
  other recent repository found (`palmentropyc/erdos-426`) concerns a
  hypergraph generalisation, not finite values. The Bitmatico bound
  above came to our attention afterwards (2026-12-30) and is credited
  here in full.

AI assistance (Muse, Meta) declared: the search, computation
and code were produced with AI assistance.
