// Erdős #426: lower bound f(10) >= 773213.
//
// f(n) = max over n-vertex graphs G of the number of isomorphism types H
// (on at most n vertices, empty graph included) such that G contains
// exactly one subgraph (vertex subset + edge subset, not necessarily
// induced) isomorphic to H.  This is the convention of David Balsa's
// submission cacjbq (VERIFIED 2026-12-28), whose 10-vertex graph was
// shown by the reviewer to give f(10) >= 251277.
//
// Here G is the explicit 29-edge graph on 10 vertices with edge mask
// 32834944354038 (bit t = edge (i,j), i<j, lexicographic order).
// We count exactly the isomorphism types of spanning subgraphs of G
// with at least 19 edges that occur exactly once.  A type with k edges
// can only occur as a subgraph with k edges, so a type counted here
// occurs exactly once among ALL subgraphs of G.  Adding the empty
// graph gives f(10) >= 773212 + 1 = 773213.  This is a lower bound
// only; the exact unique-type count of G is larger (types with fewer
// than 19 edges and on fewer than 10 vertices are not counted).
//
// Canonical forms: colour refinement (degree, then iterated neighbour /
// non-neighbour colour multisets, hashed) plus branching on the
// smallest non-singleton colour cell, minimising the 45-bit adjacency
// encoding.  The refinement partition and the branching choices are
// isomorphism-invariant, so the minimum encoding is a canonical form.
//
// Controls (all must pass):
//  1. Canonical form is invariant under random relabellings.
//  2. Balsa's 10-vertex graph (mask 6132967534972, 25 edges): exactly
//     248580 unique spanning types with >= 16 edges (the reviewer
//     reported 251276 unique spanning types in total for that graph,
//     so 2696 of them have <= 15 edges).
//  3. Main count: 773212 unique spanning types with >= 19 edges.
//
// Build: gcc -O3 -o verify426 verify426.c
// Run:   ./verify426          (about 70 s, single thread)
//        ./verify426 sample   (print canonical forms of 50 fixed dense
//                               subgraphs, for cross-checking with
//                               verify426.py)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static double now(void) {
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}
static inline uint64_t splitmix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

static int N;
static uint64_t best_enc;

static void refine(const int adj[10], int color[10], int *ncells) {
  int n = N;
  for (int iter = 0; iter < 12; iter++) {
    uint64_t key[10];
    for (int v = 0; v < n; v++) {
      uint64_t h = splitmix64((uint64_t)color[v] + 0x100);
      int a = adj[v];
      while (a) { int u = __builtin_ctz(a); a &= a - 1;
                  h += splitmix64((uint64_t)color[u] + 0x200); }
      int na = ((1 << n) - 1) & ~adj[v] & ~(1 << v);
      while (na) { int u = __builtin_ctz(na); na &= na - 1;
                   h += splitmix64((uint64_t)color[u] + 0x300); }
      key[v] = h;
    }
    int order[10]; for (int i = 0; i < n; i++) order[i] = i;
    for (int i = 1; i < n; i++) {
      int v = order[i], j = i - 1;
      while (j >= 0 && (color[order[j]] > color[v] ||
             (color[order[j]] == color[v] && key[order[j]] > key[v]))) {
        order[j + 1] = order[j]; j--;
      }
      order[j + 1] = v;
    }
    int nc2[10], nc = 0;
    for (int i = 0; i < n; i++) {
      int v = order[i];
      if (i > 0) { int u = order[i - 1];
                   if (color[u] != color[v] || key[u] != key[v]) nc++; }
      nc2[v] = nc;
    }
    nc++; memcpy(color, nc2, sizeof(int) * n);
    if (nc == *ncells || nc == n) { *ncells = nc; break; }
    *ncells = nc;
  }
}

static void branch(const int adj[10], int color0[10], int ncells0) {
  int n = N, color[10], ncells = ncells0;
  memcpy(color, color0, sizeof(int) * n);
  refine(adj, color, &ncells);
  if (ncells == n) {
    int order[10]; for (int v = 0; v < n; v++) order[color[v]] = v;
    uint64_t enc = 0; int t = 0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        if (adj[order[i]] >> order[j] & 1) enc |= 1ull << t;
        t++;
      }
    if (enc < best_enc) best_enc = enc;
    return;
  }
  int cellsize[10] = {0};
  for (int v = 0; v < n; v++) cellsize[color[v]]++;
  int target = -1, bestsz = 100;
  for (int c = 0; c < ncells; c++)
    if (cellsize[c] > 1 && cellsize[c] < bestsz) {
      bestsz = cellsize[c]; target = c;
    }
  for (int v = 0; v < n; v++) if (color[v] == target) {
    int c2[10];
    for (int u = 0; u < n; u++) {
      if (u == v) c2[u] = target;
      else if (color[u] == target) c2[u] = target + 1;
      else if (color[u] > target) c2[u] = color[u] + 1;
      else c2[u] = color[u];
    }
    branch(adj, c2, ncells + 1);
  }
}

static uint64_t canonical_mask(uint64_t mask, int n) {
  N = n;
  int adj[10] = {0}, t = 0;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      if (mask >> t & 1) { adj[i] |= 1 << j; adj[j] |= 1 << i; }
      t++;
    }
  int color[10];
  for (int v = 0; v < n; v++) color[v] = __builtin_popcount(adj[v]);
  int vals[10]; memcpy(vals, color, sizeof(int) * n);
  for (int i = 1; i < n; i++) {
    int v = vals[i], j = i - 1;
    while (j >= 0 && vals[j] > v) { vals[j + 1] = vals[j]; j--; }
    vals[j + 1] = v;
  }
  int nc = 0, rankmap[11];
  for (int i = 0; i < n; i++) {
    if (i > 0 && vals[i] != vals[i - 1]) nc++;
    rankmap[vals[i]] = nc;
  }
  nc++;
  for (int v = 0; v < n; v++) color[v] = rankmap[color[v]];
  best_enc = ~0ull;
  branch(adj, color, nc);
  return best_enc;
}

static uint64_t canonical_adj(const int adj_in[10], int n) {
  N = n;
  int adj[10]; memcpy(adj, adj_in, sizeof(int) * n);
  int color[10];
  for (int v = 0; v < n; v++) color[v] = __builtin_popcount(adj[v]);
  int vals[10]; memcpy(vals, color, sizeof(int) * n);
  for (int i = 1; i < n; i++) {
    int v = vals[i], j = i - 1;
    while (j >= 0 && vals[j] > v) { vals[j + 1] = vals[j]; j--; }
    vals[j + 1] = v;
  }
  int nc = 0, rankmap[11];
  for (int i = 0; i < n; i++) {
    if (i > 0 && vals[i] != vals[i - 1]) nc++;
    rankmap[vals[i]] = nc;
  }
  nc++;
  for (int v = 0; v < n; v++) color[v] = rankmap[color[v]];
  best_enc = ~0ull;
  branch(adj, color, nc);
  return best_enc;
}

static void radix_sort(uint64_t *a, uint64_t *b, size_t n) {
  for (int pass = 0; pass < 4; pass++) {
    static size_t cnt[65536];
    memset(cnt, 0, sizeof(cnt));
    for (size_t i = 0; i < n; i++) cnt[(a[i] >> (16 * pass)) & 0xffff]++;
    size_t sum = 0;
    for (int i = 0; i < 65536; i++) { size_t c = cnt[i]; cnt[i] = sum; sum += c; }
    for (size_t i = 0; i < n; i++) {
      uint64_t x = a[i];
      b[cnt[(x >> (16 * pass)) & 0xffff]++] = x;
    }
    uint64_t *tmp = a; a = b; b = tmp;
  }
  // 4 passes: data ends back in the original array.
}

// Count unique spanning types with >= thr edges in host graph G (n=10).
static long long count_unique_dense(uint64_t G, int thr,
                                    long long uniq_by_e[46],
                                    long long *subsets_out,
                                    long long *classes_out) {
  int ei[45], ej[45], t = 0;
  for (int i = 0; i < 10; i++)
    for (int j = i + 1; j < 10; j++) { ei[t] = i; ej[t] = j; t++; }
  int bits[45], nb = 0;
  for (int i = 0; i < t; i++) if (G >> i & 1) bits[nb++] = i;
  size_t cap = 1 << 20, nenc = 0;
  uint64_t *enc = malloc(cap * 8);
  int adj[10] = {0}, ecnt = 0;
  long long total = 1ll << nb;
  // Gray-code walk over edge subsets of G.
  for (long long i = 0; i < total; i++) {
    if (i > 0) {
      int b = bits[__builtin_ctzll(i)], u = ei[b], v = ej[b];
      if (adj[u] >> v & 1) { adj[u] &= ~(1 << v); adj[v] &= ~(1 << u); ecnt--; }
      else { adj[u] |= 1 << v; adj[v] |= 1 << u; ecnt++; }
    }
    if (ecnt < thr) continue;
    if (nenc == cap) { cap *= 2; enc = realloc(enc, cap * 8); }
    enc[nenc++] = canonical_adj(adj, 10);
  }
  uint64_t *tmp = malloc(nenc * 8);
  radix_sort(enc, tmp, nenc);
  long long uniq = 0, classes = 0;
  memset(uniq_by_e, 0, 46 * sizeof(long long));
  for (size_t i = 0; i < nenc;) {
    size_t j = i + 1;
    while (j < nenc && enc[j] == enc[i]) j++;
    classes++;
    if (j - i == 1) { uniq++; uniq_by_e[__builtin_popcountll(enc[i])]++; }
    i = j;
  }
  *subsets_out = (long long)nenc;
  *classes_out = classes;
  free(enc); free(tmp);
  return uniq;
}

static uint64_t rng_state;
static uint64_t rnd(void) {
  rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7;
  rng_state ^= rng_state << 17; return rng_state;
}

int main(int argc, char **argv) {
  const uint64_t G_MAIN = 32834944354038ull;   // 29 edges
  const uint64_t G_BALSA = 6132967534972ull;   // 25 edges, Balsa cacjbq
  double t0 = now();

  if (argc > 1 && strcmp(argv[1], "sample") == 0) {
    // 50 fixed dense subgraphs: delete a seeded set of <= 9 host edges.
    int ei[45], ej[45], t = 0;
    for (int i = 0; i < 10; i++)
      for (int j = i + 1; j < 10; j++) { ei[t] = i; ej[t] = j; t++; }
    int bits[45], nb = 0;
    for (int i = 0; i < t; i++) if (G_MAIN >> i & 1) bits[nb++] = i;
    rng_state = 424242;
    for (int s = 0; s < 50; s++) {
      uint64_t mask = G_MAIN;
      int del = rnd() % 10;
      for (int d = 0; d < del; d++) mask &= ~(1ull << bits[rnd() % nb]);
      printf("%llu %llu\n", (unsigned long long)mask,
             (unsigned long long)canonical_mask(mask, 10));
    }
    return 0;
  }

  // Control 1: invariance under relabelling.
  rng_state = 1234567;
  for (int trial = 0; trial < 200; trial++) {
    uint64_t mask = rnd() & ((1ull << 45) - 1);
    int perm[10]; for (int i = 0; i < 10; i++) perm[i] = i;
    for (int i = 9; i > 0; i--) {
      int j = rnd() % (i + 1), tmp = perm[i]; perm[i] = perm[j]; perm[j] = tmp;
    }
    int ei[45], ej[45], t = 0;
    for (int i = 0; i < 10; i++)
      for (int j = i + 1; j < 10; j++) { ei[t] = i; ej[t] = j; t++; }
    uint64_t mask2 = 0;
    for (int e = 0; e < 45; e++) if (mask >> e & 1) {
      int a = perm[ei[e]], b = perm[ej[e]];
      if (a > b) { int tmp = a; a = b; b = tmp; }
      int idx = 0;
      for (int i = 0; i < 10; i++)
        for (int j = i + 1; j < 10; j++) {
          if (i == a && j == b) mask2 |= 1ull << idx;
          idx++;
        }
    }
    if (canonical_mask(mask, 10) != canonical_mask(mask2, 10)) {
      printf("FAIL relabelling invariance trial %d\n", trial);
      return 1;
    }
  }
  printf("control 1 PASS: canonical form invariant under 200 relabellings (%.2f s)\n",
         now() - t0);

  // Control 2: Balsa's graph, dense part.
  long long uniq_by_e[46], subsets, classes;
  long long u = count_unique_dense(G_BALSA, 16, uniq_by_e, &subsets, &classes);
  printf("control 2: Balsa graph unique spanning types with >=16 edges = %lld "
         "(subsets %lld, classes %lld, %.2f s)\n", u, subsets, classes, now() - t0);
  if (u != 248580) { printf("FAIL control 2 expected 248580\n"); return 1; }

  // Main count.
  u = count_unique_dense(G_MAIN, 19, uniq_by_e, &subsets, &classes);
  printf("main: G mask=%llu edges=%d, unique spanning types with >=19 edges = %lld\n",
         (unsigned long long)G_MAIN, __builtin_popcountll(G_MAIN), u);
  printf("  subsets=%lld classes=%lld time=%.2f s\n", subsets, classes, now() - t0);
  printf("  unique by edge count:");
  for (int e = 0; e < 46; e++) if (uniq_by_e[e]) printf(" %d:%lld", e, uniq_by_e[e]);
  printf("\n");
  if (u != 773212) { printf("FAIL main expected 773212\n"); return 1; }
  printf("f(10) >= %lld + 1 (empty graph) = %lld\n", u, u + 1);
  printf("PASS\n");
  return 0;
}
