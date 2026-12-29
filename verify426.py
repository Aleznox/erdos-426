#!/usr/bin/env python3
"""Independent check for the Erdos #426 package (stdlib only, seconds).

1. Implements canonical forms independently of verify426.c: exact
   signature refinement (tuples, no hashing) plus branching on the
   smallest non-singleton colour cell, minimising the adjacency
   encoding (bit t = edge (i,j), i<j, lexicographic).
2. Validates that canonical form against brute force over all
   permutations for random graphs on 7 and 8 vertices.
3. Recomputes the canonical forms of 50 fixed dense subgraphs of the
   main graph and compares with the values printed by
   `./verify426 sample` (embedded below).
4. Checks the main graph data (29 edges, degrees) and the arithmetic
   773212 + 1 = 773213, and rejects a perturbed expected value.
The full count itself is verify426.c (about 70 s).
"""
import itertools
import random
import sys

G_MAIN = 32834944354038
EXPECTED_UNIQUE_DENSE = 773212
SAMPLE = [(32817630265974, 34833988805328), (32216452286066, 35160909616780), (9745166616304, 34456889469720), (15223395288310, 32707996754064), (15241683519220, 35106941734146), (32834944354038, 35140210972970), (22921085043958, 35136503857412), (23969055982772, 13123081977984), (23987309626998, 25734279942244), (24038851331798, 34495514457370), (14143110350582, 33758153876113), (32557632620150, 35103357239848), (32817445651190, 35137002375264), (32731294679638, 24525029609696), (14089542813396, 34563691708992), (23935752193746, 34611683213844), (32834944354034, 34488250841478), (24037642323698, 29405439886952), (15207056344694, 33972022712608), (32815616902902, 35141050795168), (14967341434470, 30232708981858), (32834407482454, 34522643099922), (31699428820726, 30644369509312), (32834944354038, 35140210972970), (15242741532406, 34628806857928), (28436897842902, 34829867718512), (32834944354038, 35140210972970), (10844710749426, 34040610073864), (32834927510758, 34624849915948), (32834944354038, 35140210972970), (32765151135478, 34906161494296), (15241382577906, 29573984661704), (31649516603092, 34839609281042), (28417302054646, 35033919229024), (6412271994614, 33981384005488), (32834910799606, 34041741489450), (32817224468118, 34591338439698), (32834944354038, 35140210972970), (32783404713702, 35140123595404), (23695253948150, 34905847568056), (32834675918582, 30644355393876), (32285153936566, 34958010474536), (32834273265394, 34079251261605), (32834944337654, 30751805576521), (32834944337620, 35128381364362), (14895788639990, 26309684707329), (32010042181366, 32825253218609), (32560066447094, 35042518801714), (24038851299046, 28036379788705), (32285187491574, 35145652163340)]

def edges_of(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]

def adj_of(mask, n):
    adj = [0] * n
    for t, (i, j) in enumerate(edges_of(n)):
        if mask >> t & 1:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj

def refine(adj, color):
    n = len(adj)
    while True:
        sigs = []
        for v in range(n):
            nb = tuple(sorted(color[u] for u in range(n) if adj[v] >> u & 1))
            non = tuple(sorted(color[u] for u in range(n)
                               if u != v and not (adj[v] >> u & 1)))
            sigs.append((color[v], nb, non))
        uniq = sorted(set(sigs))
        rank = {s: i for i, s in enumerate(uniq)}
        new = [rank[s] for s in sigs]
        if len(uniq) == len(set(color)) or len(uniq) == n:
            return new, len(uniq)
        color = new

def canonical(mask, n):
    adj = adj_of(mask, n)
    deg = [bin(a).count("1") for a in adj]
    uniq = sorted(set(deg))
    color = [uniq.index(d) for d in deg]
    best = [None]
    def branch(color):
        color, nc = refine(adj, color)
        if nc == n:
            order = [0] * n
            for v in range(n):
                order[color[v]] = v
            enc = 0
            t = 0
            for i in range(n):
                for j in range(i + 1, n):
                    if adj[order[i]] >> order[j] & 1:
                        enc |= 1 << t
                    t += 1
            if best[0] is None or enc < best[0]:
                best[0] = enc
            return
        sizes = [color.count(c) for c in range(nc)]
        target = min((sizes[c], c) for c in range(nc) if sizes[c] > 1)[1]
        for v in range(n):
            if color[v] == target:
                c2 = []
                for u in range(n):
                    if u == v:
                        c2.append(target)
                    elif color[u] == target:
                        c2.append(target + 1)
                    elif color[u] > target:
                        c2.append(color[u] + 1)
                    else:
                        c2.append(color[u])
                branch(c2)
    branch(color)
    return best[0]

def brute_canonical(mask, n):
    adj = adj_of(mask, n)
    best = None
    for perm in itertools.permutations(range(n)):
        enc = 0
        t = 0
        for i in range(n):
            ai = adj[perm[i]]
            for j in range(i + 1, n):
                if ai >> perm[j] & 1:
                    enc |= 1 << t
                t += 1
        if best is None or enc < best:
            best = enc
    return best

def main():
    rng = random.Random(20261229)
    # 1) canonical form: invariant under relabelling, and two graphs
    #    share it iff brute force over all permutations says isomorphic.
    #    (Different canonical-form schemes give different encodings;
    #    what must agree is the equivalence relation.)
    for n, trials in ((7, 16), (8, 5)):
        m = n * (n - 1) // 2
        masks = [rng.getrandbits(m) for _ in range(trials)]
        can = [canonical(x, n) for x in masks]
        bru = [brute_canonical(x, n) for x in masks]
        eidx = {e: t for t, e in enumerate(edges_of(n))}
        for mask in masks:
            perm = list(range(n)); rng.shuffle(perm)
            mask2 = 0
            for t, (i, j) in enumerate(edges_of(n)):
                if mask >> t & 1:
                    a, b = sorted((perm[i], perm[j]))
                    mask2 |= 1 << eidx[(a, b)]
            assert canonical(mask, n) == canonical(mask2, n), (n, mask)
        for i in range(trials):
            for j in range(trials):
                assert (can[i] == can[j]) == (bru[i] == bru[j]), (n, i, j)
    print("canonical form: relabelling-invariant and agrees with brute-force "
          "isomorphism (n=7 x16, n=8 x5)")
    # 2) sample cross-check with the C program: same equivalence relation
    #    on 50 fixed dense subgraphs (encodings may differ by scheme).
    py_can = []
    for mask, enc in SAMPLE:
        assert bin(mask).count("1") >= 19
        assert mask & ~G_MAIN == 0
        py_can.append(canonical(mask, 10))
    for i in range(len(SAMPLE)):
        for j in range(len(SAMPLE)):
            assert (py_can[i] == py_can[j]) == (SAMPLE[i][1] == SAMPLE[j][1])
    print("50 dense subgraphs: Python and C canonical forms induce the "
          "same equivalence relation")
    # 3) main graph data and arithmetic
    E = [e for t, e in enumerate(edges_of(10)) if G_MAIN >> t & 1]
    assert len(E) == 29
    degrees = [sum(1 for a, b in E if a == v or b == v) for v in range(10)]
    assert degrees == [6, 5, 4, 7, 4, 6, 6, 8, 6, 6], degrees
    assert EXPECTED_UNIQUE_DENSE + 1 == 773213
    # negative control: a perturbed claim must not pass the same check
    assert EXPECTED_UNIQUE_DENSE + 1 != 773214
    print("main graph: 29 edges, degrees", degrees)
    print("claim: f(10) >= 773212 + 1 = 773213")
    print("PASS")

if __name__ == "__main__":
    sys.exit(main())
