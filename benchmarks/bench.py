"""Benchmarks / censuses for rainbowbip-lab.  Run: python3 -m benchmarks.bench"""

import math
import random
import time
from collections import Counter
from itertools import combinations

from rainbowbip.core import (
    branching_solutions, canonical_missing, cegis_search, census_identical_n3,
    census_n2, complete, connectivity_matrix, count_rainbow_paths,
    edge_count, family_isolate, family_pendant_column, family_twin_pendant,
    has_rainbow_path, identical, is_connected,
    is_rainbow_hamiltonian_connected, mask_of_edges, missing_masks,
    path_clauses, random_system, rotate_family, thresholds,
    weak_member_system,
)


def table(title):
    print(f"\n== {title} ==")


def main():
    t0 = time.time()

    table("1. Census n=2: all 4096 systems by (min edges, path, conn)")
    cnt, exc = census_n2()
    for k in sorted(cnt):
        print(f"  min_edges={k[0]} path={k[1]} conn={k[2]}: {cnt[k]}")
    print(f"  connectivity exceptions at min>=3: {len(exc)} {sorted(exc)}"
          "  (identical members, K22 minus one edge)")

    table("2. n=3 thresholds: exact exception classification by search")
    cls = path_clauses(3)
    print(f"  path clauses: {len(cls)}")
    sols, nodes = branching_solutions(cls, 2, 5)   # t=7 > 6
    print(f"  path t=7 (cap 2): solutions={len(sols)} nodes={nodes}"
          "  -> no exceptions above threshold")
    sols, nodes = branching_solutions(cls, 3, 5)   # t=6
    orbits = {canonical_missing(missing_masks(s, 3), 3) for s in sols}
    print(f"  path t=6 (cap 3): solutions={len(sols)} nodes={nodes}"
          f" orbits={len(orbits)} (identical, one vertex isolated)")
    sols5, nodes5 = branching_solutions(cls, 4, 5)  # t=5
    conn5 = [s for s in sols5
             if any(is_connected(3, complete(3) & ~m)
                    for m in missing_masks(s, 3))]
    orbits5 = Counter(canonical_missing(missing_masks(s, 3), 3)
                      for s in conn5)
    print(f"  path t=5 (cap 4): branching solutions={len(sols5)}"
          f" nodes={nodes5}; with a connected member={len(conn5)}"
          f" in {len(orbits5)} orbits {sorted(orbits5.values(), reverse=True)}"
          " (all identical members, saturated)")
    cls8 = path_clauses(3, 0, 3)
    sols, nodes = branching_solutions(cls8, 1, 5)  # conn t=8 > 7
    print(f"  conn t=8 pair(0,3) (cap 1): solutions={len(sols)}"
          f" nodes={nodes} -> no exceptions above threshold")
    union = set()
    per_pair = []
    for x in range(3):
        for y in range(3):
            s_, _ = branching_solutions(path_clauses(3, x, 3 + y), 2, 5)
            per_pair.append(len(s_))
            union |= {missing_masks(s, 3) for s in s_}
    print(f"  conn t=7 (cap 2): per-pair solutions={per_pair},"
          f" union={len(union)} systems, all identical members:"
          f" {all(len(set(s)) == 1 for s in union)}"
          " (= every K33 minus any 2 edges, synchronised)")

    table("3. Identical-member census n=3 (512 graphs)")
    cnt = census_identical_n3()
    for k in sorted(cnt):
        print(f"  edges={k[0]} connected={k[1]} path={k[2]}"
              f" hamconn={k[3]}: {cnt[k]}")

    table("4. Identical members n=4 by missing edges k")
    for k in range(0, 8):
        tot = hp = hc = 0
        for miss in combinations(range(16), k):
            g = complete(4)
            for e in miss:
                g &= ~(1 << e)
            mem = identical(4, g)
            tot += 1
            hp += has_rainbow_path(4, mem)
            hc += is_rainbow_hamiltonian_connected(4, mem)
        print(f"  missing={k} edges={16-k} total={tot} path={hp}"
              f" hamconn={hc}")

    table("5. Extremal families A/B/C vs thresholds, n=2..7")
    for n in range(2, 8):
        ta, tb, tc = thresholds(n)
        A, B, C = (family_isolate(n), family_twin_pendant(n),
                   family_pendant_column(n))
        print(f"  n={n} A isolate e={edge_count(A[0])}/{tb}"
              f" path={has_rainbow_path(n, A)} |"
              f" B twin-pendant e={edge_count(B[0])}/{ta}"
              f" conn-member={is_connected(n, B[0])}"
              f" path={has_rainbow_path(n, B)} |"
              f" C pendant-col e={edge_count(C[0])}/{tc}"
              f" conn rowsums={[sum(r) for r in connectivity_matrix(n, C)]}")

    table("6. Synchronised vs rotated extremal patterns")
    for n in (3, 4, 5):
        print(f"  n={n} rotate isolate path="
              f"{has_rainbow_path(n, rotate_family(n, 'isolate'))}"
              f" rotate twin path="
              f"{has_rainbow_path(n, rotate_family(n, 'twin'))}"
              f" rotate pendant conn rowsums="
              f"{[sum(r) for r in connectivity_matrix(n, rotate_family(n, 'pendant'))]}")

    table("7. Weak members (rest complete): per-member condition is"
          " not necessary")
    for n in (3, 4):
        matching = mask_of_edges(n, [(x, x) for x in range(n)])
        for weak, label in [(0, "empty"), (1, "one edge"),
                            (matching, "matching")]:
            mem = weak_member_system(n, [weak])
            pairs = sum(sum(r) for r in connectivity_matrix(n, mem))
            print(f"  n={n} one weak [{label}] path="
                  f"{has_rainbow_path(n, mem)} conn pairs={pairs}/{n*n}")
        for w2, label in [(1, "same edge"), (2, "share x"),
                          (1 << (n + 1), "disjoint")]:
            mem = weak_member_system(n, [1, w2])
            pairs = sum(sum(r) for r in connectivity_matrix(n, mem))
            print(f"  n={n} two weak single edges [{label}] path="
                  f"{has_rainbow_path(n, mem)} conn pairs={pairs}/{n*n}")

    table("8. Complete system: DP count vs closed form")
    for n in (2, 3, 4):
        mem = identical(n, complete(n))
        tot = count_rainbow_paths(n, mem)
        pair = count_rainbow_paths(n, mem, 0, n)
        print(f"  n={n} sequences={tot}"
              f" 2*n!^2*(2n-1)!={2 * math.factorial(n)**2 * math.factorial(2*n-1)}"
              f" pair(0,n)={pair}"
              f" ((n-1)!)^2*(2n-1)!={math.factorial(n-1)**2 * math.factorial(2*n-1)}")

    table("9. Random systems at/below thresholds (seed 1)")
    rng = random.Random(1)
    for n, cap, trials in [(3, 2, 200), (3, 3, 200), (3, 4, 200),
                           (4, 3, 60), (4, 4, 60), (4, 6, 60)]:
        ok = okc = 0
        for _ in range(trials):
            mem = random_system(n, cap, rng)
            ok += has_rainbow_path(n, mem)
            okc += is_rainbow_hamiltonian_connected(n, mem)
        print(f"  n={n} missing/member={cap} (edges={n*n-cap})"
              f" path {ok}/{trials} conn {okc}/{trials}")

    table("10. Ablations + n=4 search effort")
    n = 3
    mem = weak_member_system(n, [1, 1])
    union_g = 0
    for g in mem:
        union_g |= g
    print(f"  reuse allowed (union graph complete): ordinary path="
          f"{has_rainbow_path(n, identical(n, union_g))},"
          f" rainbow path={has_rainbow_path(n, mem)}"
          " (two members share their only edge)")
    fewer = tuple([complete(n)] * (2 * n - 2))
    print(f"  only 2n-2 complete members: rainbow path="
          f"{has_rainbow_path(n, fewer)} (needs 2n-1 distinct members)")
    sols, nodes = cegis_search(4, 2, start=0, end=4, fix_first=True)
    print(f"  n=4 conn t=14 (cap 2) CEGIS: solutions={len(sols)}"
          f" nodes={nodes} -> no exceptions above threshold")
    sols, nodes = cegis_search(4, 3, node_cap=20000, fix_first=True)
    print(f"  n=4 path t=13 (cap 3) CEGIS node-capped: solutions="
          f"{len(sols)} nodes={nodes} (no exception found; not a proof)")
    sols, nodes = cegis_search(4, 4, fix_first=True)
    print(f"  n=4 path t=12 (cap 4) CEGIS: solutions={len(sols)}"
          f" nodes={nodes} missing="
          f"{[sorted(e for i, e in sols[0] if i == k) for k in range(7)]}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
