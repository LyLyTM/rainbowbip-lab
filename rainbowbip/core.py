"""Rainbow Hamiltonian properties in balanced bipartite graph systems.

Exact laboratory for the setting of Zou--You--Zhang (arXiv:2612.40209,
abstract only).  A system is a tuple of ``2n-1`` bipartite graphs on the
same bipartition ``X = {0..n-1}``, ``Y = {n..2n-1}``; each member is an
``n*n``-bit mask, bit ``x*n+y`` for the edge ``(x, n+y)``.  A rainbow
Hamiltonian path uses each member exactly once.  "Rainbow Hamiltonian
connectivity" is formalised here as: for every ``x in X`` and ``y in Y``
there is a rainbow Hamiltonian path from ``x`` to ``n+y`` (the precise
definition of the paper needs the full text).

Everything is exact: DP over (vertex mask, member mask, last vertex),
full censuses for n=2 and for identical-member systems at n=3, and a
hitting-set / counterexample-guided search over missing edges that
proves non-existence of exceptional systems above the thresholds for
n=3 (all three cases) and n=4 (connectivity), and enumerates the
branching solutions at the thresholds for n=3.
"""

from collections import Counter
from itertools import combinations, permutations
import random


# ---------------------------------------------------------------- basics

def complete(n):
    return (1 << (n * n)) - 1


def mask_without(n, missing):
    """Complete bipartite mask minus the given (x, y) edges."""
    g = complete(n)
    for x, y in missing:
        g &= ~(1 << (x * n + y))
    return g


def mask_of_edges(n, edges):
    g = 0
    for x, y in edges:
        g |= 1 << (x * n + y)
    return g


def edge_count(g):
    return bin(g).count("1")


def identical(n, g):
    return tuple([g] * (2 * n - 1))


def adjacency(n, members):
    """adj[i][v] = list of neighbours of v in member i."""
    adj = [[[] for _ in range(2 * n)] for _ in members]
    for i, g in enumerate(members):
        for x in range(n):
            for y in range(n):
                if g >> (x * n + y) & 1:
                    adj[i][x].append(n + y)
                    adj[i][n + y].append(x)
    return adj


def is_connected(n, g):
    adj = [[] for _ in range(2 * n)]
    for x in range(n):
        for y in range(n):
            if g >> (x * n + y) & 1:
                adj[x].append(n + y)
                adj[n + y].append(x)
    seen = {0}
    stack = [0]
    while stack:
        v = stack.pop()
        for w in adj[v]:
            if w not in seen:
                seen.add(w)
                stack.append(w)
    return len(seen) == 2 * n


def thresholds(n):
    """(path with a connected member, path unconditional, connectivity)."""
    return (n * n - 2 * n + 2, n * n - n, n * n - n + 1)


# ------------------------------------------------------- rainbow DP core

def count_rainbow_paths(n, members, start=None, end=None):
    """Exact number of rainbow Hamiltonian paths (member assignments
    counted separately).  Paths are counted as sequences; with no fixed
    start each undirected path is counted twice (once per direction),
    except that a path and its reverse use the same member assignment
    reversed, so the count is exactly twice the undirected count."""
    adj = adjacency(n, members)
    m = len(members)
    starts = [start] if start is not None else range(2 * n)
    states = Counter({(1 << s, 0, s): 1 for s in starts})
    for _ in range(2 * n - 1):
        new = Counter()
        for (vm, mm, last), c in states.items():
            for i in range(m):
                if mm >> i & 1:
                    continue
                for v in adj[i][last]:
                    if not vm >> v & 1:
                        new[(vm | (1 << v), mm | (1 << i), v)] += c
        states = new
        if not states:
            return 0
    return sum(c for (vm, mm, last), c in states.items()
               if end is None or last == end)


def has_rainbow_path(n, members, start=None, end=None):
    """Existence via DP over (vertex mask, last) -> set of member masks;
    identical members collapse to the ordinary Hamiltonian DP."""
    if len(set(members)) == 1 and len(members) >= 2 * n - 1:
        g = members[0]
        adj = [[] for _ in range(2 * n)]
        for x in range(n):
            for y in range(n):
                if g >> (x * n + y) & 1:
                    adj[x].append(n + y)
                    adj[n + y].append(x)
        starts = [start] if start is not None else range(2 * n)
        states = {(1 << s, s) for s in starts}
        for _ in range(2 * n - 1):
            states = {(vm | (1 << v), v) for vm, last in states
                      for v in adj[last] if not vm >> v & 1}
            if not states:
                return False
        return any(end is None or last == end for vm, last in states)
    adj = adjacency(n, members)
    m = len(members)
    starts = [start] if start is not None else range(2 * n)
    states = {}
    for s in starts:
        states[(1 << s, s)] = {0}
    for _ in range(2 * n - 1):
        new = {}
        for (vm, last), mms in states.items():
            for i in range(m):
                bit = 1 << i
                for v in adj[i][last]:
                    if vm >> v & 1:
                        continue
                    key = (vm | (1 << v), v)
                    s = new.get(key)
                    if s is None:
                        s = new[key] = set()
                    for mm in mms:
                        if not mm & bit:
                            s.add(mm | bit)
        states = {k: v for k, v in new.items() if v}
        if not states:
            return False
    return any(end is None or last == end for vm, last in states)


def connectivity_matrix(n, members):
    return [[has_rainbow_path(n, members, x, n + y) for y in range(n)]
            for x in range(n)]


def is_rainbow_hamiltonian_connected(n, members):
    return all(all(row) for row in connectivity_matrix(n, members))


def find_rainbow_path(n, members, start=None, end=None):
    """One rainbow Hamiltonian path as a list of (member, edge) or None,
    by plain DFS (fast on dense systems)."""
    m = len(members)
    adj = [[0] * (2 * n) for _ in range(m)]
    for i, g in enumerate(members):
        for x in range(n):
            row = 0
            for y in range(n):
                if g >> (x * n + y) & 1:
                    row |= 1 << (n + y)
            adj[i][x] = row
            col = 0
            for xx in range(n):
                if g >> (xx * n + x) & 1:
                    col |= 1 << xx
            adj[i][n + x] = col
    full = (1 << (2 * n)) - 1

    def dfs(vm, mm, last, path):
        if vm == full:
            return path if (end is None or last == end) else None
        for i in range(m):
            if mm >> i & 1:
                continue
            nb = adj[i][last] & ~vm
            while nb:
                b = nb & -nb
                v = b.bit_length() - 1
                nb ^= b
                if end is not None and v == end and vm | b != full:
                    continue
                x, y = (last, v - n) if last < n else (v, last - n)
                r = dfs(vm | b, mm | (1 << i), v, path + [(i, x * n + y)])
                if r is not None:
                    return r
        return None

    starts = [start] if start is not None else list(range(2 * n))
    for s in starts:
        r = dfs(1 << s, 0, s, [])
        if r is not None:
            return r
    return None


# ------------------------------------------------------------ families

def family_isolate(n):
    """Identical members, x0 isolated: n^2-n edges, no Hamiltonian path."""
    return identical(n, mask_without(n, [(0, y) for y in range(n)]))


def family_twin_pendant(n):
    """Identical members, x0 and x1 both adjacent only to y0:
    n^2-2n+2 edges, connected, no Hamiltonian path (n>=3)."""
    miss = [(0, y) for y in range(1, n)] + [(1, y) for y in range(1, n)]
    return identical(n, mask_without(n, miss))


def family_pendant_column(n):
    """Identical members, y0 adjacent only to x_{n-1}: n^2-n+1 edges,
    Hamiltonian path exists but connectivity fails."""
    return identical(n, mask_without(n, [(x, 0) for x in range(n - 1)]))


def rotate_family(n, kind):
    """The extremal missing pattern rotated through the members instead
    of synchronised: kind in {'isolate', 'twin', 'pendant'}."""
    out = []
    for i in range(2 * n - 1):
        if kind == "isolate":
            miss = [(i % n, y) for y in range(n)]
        elif kind == "twin":
            miss = ([(i % n, y) for y in range(1, n)]
                    + [((i + 1) % n, y) for y in range(1, n)])
        elif kind == "pendant":
            miss = [(x, i % n) for x in range(n - 1)]
        else:
            raise ValueError(kind)
        out.append(mask_without(n, miss))
    return tuple(out)


def weak_member_system(n, weak_masks):
    """All members complete except the given weak ones (placed last)."""
    k = len(weak_masks)
    return tuple([complete(n)] * (2 * n - 1 - k) + list(weak_masks))


# ------------------------------------------------- exception search (SAT)

def ham_paths(n, start=None, end=None):
    """Undirected Hamiltonian paths of K_{n,n} as X-first sequences."""
    res = []
    for xp in permutations(range(n)):
        for yp in permutations(range(n, 2 * n)):
            seq = []
            for a, b in zip(xp, yp):
                seq += [a, b]
            if start is not None and seq[0] != start:
                continue
            if end is not None and seq[-1] != end:
                continue
            res.append(tuple(seq))
    return res


def path_clauses(n, start=None, end=None):
    """Clauses over missing-edge variables (member, edge): a missing set
    is exceptional (no rainbow path) iff it hits every clause, where a
    clause is one Hamiltonian path together with a bijection assigning
    its edges to members."""
    m = 2 * n - 1
    cls = set()
    for seq in ham_paths(n, start, end):
        edges = []
        for k in range(m):
            u, v = seq[k], seq[k + 1]
            x, y = (u, v - n) if u < n else (v, u - n)
            edges.append(x * n + y)
        for perm in permutations(range(m)):
            cls.add(tuple(sorted((perm[k], edges[k]) for k in range(m))))
    return [set(c) for c in cls]


def branching_solutions(clauses, cap, m, limit=10 ** 9, node_cap=10 ** 9):
    """Enumerate branching solutions of the hitting problem: missing
    sets with at most ``cap`` missing edges per member hitting every
    clause, generated by branching on an unsatisfied clause (include
    one option, exclude the previous ones).  Every exceptional missing
    set contains one of the generated solutions (follow its choices),
    so if all generated solutions saturate the cap, they are exactly
    the exceptional systems.  Returns (solutions, nodes)."""
    sols = []
    nodes = [0]

    def rec(included, excluded, counts):
        if len(sols) >= limit or nodes[0] > node_cap:
            return
        nodes[0] += 1
        best_opts = None
        for c in clauses:
            if c & included:
                continue
            opts = [v for v in c
                    if v not in excluded and counts[v[0]] < cap]
            if not opts:
                return
            if best_opts is None or len(opts) < len(best_opts):
                best_opts = opts
                if len(opts) == 1:
                    break
        if best_opts is None:
            sols.append(set(included))
            return
        excl = set(excluded)
        for v in best_opts:
            counts[v[0]] += 1
            rec(included | {v}, excl, counts)
            counts[v[0]] -= 1
            excl.add(v)
            if len(sols) >= limit or nodes[0] > node_cap:
                return

    rec(set(), set(), [0] * m)
    return sols, nodes[0]


def cegis_search(n, cap, start=None, end=None, limit=1,
                 node_cap=300000, fix_first=False):
    """Counterexample-guided search for an exceptional missing set with
    at most ``cap`` missing edges per member (no clause enumeration:
    each node exhibits a rainbow path in the current system and
    branches on deleting one of its (member, edge) pairs).
    ``fix_first`` fixes (member 0, edge 0) missing, valid by the
    transitivity of the symmetry group on (member, edge) pairs when
    only existence is in question.  Returns (solutions, nodes); hitting
    the node cap with no solution is NOT a proof of non-existence."""
    m = 2 * n - 1
    sols = []
    nodes = [0]

    def rec(included, excluded, counts):
        if len(sols) >= limit or nodes[0] > node_cap:
            return
        nodes[0] += 1
        members = []
        for i in range(m):
            g = complete(n)
            for (j, e) in included:
                if j == i:
                    g &= ~(1 << e)
            members.append(g)
        path = find_rainbow_path(n, tuple(members), start, end)
        if path is None:
            sols.append(set(included))
            return
        opts = [v for v in path
                if v not in excluded and counts[v[0]] < cap]
        opts.sort(key=lambda v: -counts[v[0]])
        excl = set(excluded)
        for v in opts:
            counts[v[0]] += 1
            rec(included | {v}, excl, counts)
            counts[v[0]] -= 1
            excl.add(v)
            if len(sols) >= limit or nodes[0] > node_cap:
                return

    if fix_first:
        counts = [0] * m
        counts[0] = 1
        rec({(0, 0)}, set(), counts)
    else:
        rec(set(), set(), [0] * m)
    return sols, nodes[0]


def missing_masks(sol, n):
    masks = [0] * (2 * n - 1)
    for i, e in sol:
        masks[i] |= 1 << e
    return tuple(masks)


def canonical_missing(masks, n):
    """Canonical form of a tuple of missing-edge masks under permuting
    X, permuting Y, transposing, and permuting members."""
    best = None
    for px in permutations(range(n)):
        for py in permutations(range(n)):
            for tr in (0, 1):
                out = []
                for mask in masks:
                    nm = 0
                    for x in range(n):
                        for y in range(n):
                            if mask >> (x * n + y) & 1:
                                a, b = (py[y], px[x]) if tr else (px[x], py[y])
                                nm |= 1 << (a * n + b)
                    out.append(nm)
                key = tuple(sorted(out))
                if best is None or key < best:
                    best = key
    return best


def system_from_missing(n, masks):
    return tuple(complete(n) & ~mask for mask in masks)


# ------------------------------------------------------------- censuses

def census_n2():
    """All 16^3 systems at n=2, keyed by (min edges, has path, conn)."""
    cnt = Counter()
    exceptions = []
    for a in range(16):
        for b in range(16):
            for c in range(16):
                mem = (a, b, c)
                mine = min(edge_count(g) for g in mem)
                hp = has_rainbow_path(2, mem)
                hc = is_rainbow_hamiltonian_connected(2, mem)
                cnt[(mine, hp, hc)] += 1
                if mine >= 3 and not hc:
                    exceptions.append(mem)
    return cnt, exceptions


def census_identical_n3():
    """All 512 identical-member systems at n=3, keyed by
    (edges, member connected, has path, Hamiltonian-connected)."""
    cnt = Counter()
    for g in range(512):
        mem = identical(3, g)
        cnt[(edge_count(g), is_connected(3, g),
             has_rainbow_path(3, mem),
             is_rainbow_hamiltonian_connected(3, mem))] += 1
    return cnt


def random_system(n, missing_per_member, rng):
    mem = []
    for _ in range(2 * n - 1):
        miss = rng.sample(range(n * n), missing_per_member)
        g = complete(n)
        for e in miss:
            g &= ~(1 << e)
        mem.append(g)
    return tuple(mem)
