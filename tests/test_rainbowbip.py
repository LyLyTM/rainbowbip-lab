import math
import unittest
from itertools import combinations

from rainbowbip.core import (
    branching_solutions, canonical_missing, cegis_search, census_n2,
    complete, connectivity_matrix, count_rainbow_paths, edge_count,
    family_isolate, family_pendant_column, family_twin_pendant,
    find_rainbow_path, has_rainbow_path, identical, is_connected,
    is_rainbow_hamiltonian_connected, mask_of_edges, missing_masks,
    path_clauses, rotate_family, system_from_missing, thresholds,
    weak_member_system,
)


class TestCounts(unittest.TestCase):
    def test_complete_counts(self):
        for n in (2, 3, 4):
            mem = identical(n, complete(n))
            self.assertEqual(count_rainbow_paths(n, mem),
                             2 * math.factorial(n) ** 2
                             * math.factorial(2 * n - 1))
            self.assertEqual(count_rainbow_paths(n, mem, 0, n),
                             math.factorial(n - 1) ** 2
                             * math.factorial(2 * n - 1))

    def test_find_path_valid(self):
        n = 4
        mem = rotate_family(n, "isolate")
        path = find_rainbow_path(n, mem)
        self.assertIsNotNone(path)
        self.assertEqual(sorted(i for i, e in path), list(range(2 * n - 1)))
        for i, e in path:
            self.assertTrue(mem[i] >> e & 1)

    def test_fewer_members_impossible(self):
        self.assertFalse(has_rainbow_path(3, tuple([complete(3)] * 4)))


class TestCensusN2(unittest.TestCase):
    def test_census(self):
        cnt, exc = census_n2()
        self.assertEqual(sum(cnt.values()), 4096)
        self.assertEqual(cnt[(3, True, False)], 4)
        self.assertEqual(cnt[(2, False, False)], 6)
        self.assertEqual(sorted(exc), [(7, 7, 7), (11, 11, 11),
                                       (13, 13, 13), (14, 14, 14)])


class TestThresholdsN3(unittest.TestCase):
    def test_path_above_threshold_none(self):
        sols, _ = branching_solutions(path_clauses(3), 2, 5)
        self.assertEqual(sols, [])

    def test_path_at_threshold_exactly_six(self):
        sols, _ = branching_solutions(path_clauses(3), 3, 5)
        self.assertEqual(len(sols), 6)
        for s in sols:
            masks = missing_masks(s, 3)
            self.assertEqual(len(set(masks)), 1)          # identical
            self.assertEqual(edge_count(masks[0]), 3)      # saturated
            self.assertFalse(has_rainbow_path(
                3, system_from_missing(3, masks)))
        orbits = {canonical_missing(missing_masks(s, 3), 3) for s in sols}
        self.assertEqual(len(orbits), 1)

    def test_conn_above_threshold_none(self):
        sols, _ = branching_solutions(path_clauses(3, 0, 3), 1, 5)
        self.assertEqual(sols, [])

    def test_conn_at_threshold_union_36(self):
        union = set()
        for x in range(3):
            for y in range(3):
                sols, _ = branching_solutions(
                    path_clauses(3, x, 3 + y), 2, 5)
                self.assertEqual(len(sols), 16)
                union |= {missing_masks(s, 3) for s in sols}
        self.assertEqual(len(union), 36)
        for masks in union:
            self.assertEqual(len(set(masks)), 1)
            self.assertEqual(edge_count(masks[0]), 2)

    def test_threshold_values(self):
        self.assertEqual(thresholds(3), (5, 6, 7))
        self.assertEqual(thresholds(4), (10, 12, 13))


class TestFamilies(unittest.TestCase):
    def test_extremal_families(self):
        for n in range(3, 8):
            ta, tb, tc = thresholds(n)
            A, B, C = (family_isolate(n), family_twin_pendant(n),
                       family_pendant_column(n))
            self.assertEqual(edge_count(A[0]), tb)
            self.assertFalse(has_rainbow_path(n, A))
            self.assertEqual(edge_count(B[0]), ta)
            self.assertTrue(is_connected(n, B[0]))
            self.assertFalse(has_rainbow_path(n, B))
            self.assertEqual(edge_count(C[0]), tc)
            self.assertTrue(has_rainbow_path(n, C))
            self.assertFalse(is_rainbow_hamiltonian_connected(n, C))

    def test_rotated_patterns_survive(self):
        for n in (3, 4, 5):
            self.assertTrue(has_rainbow_path(
                n, rotate_family(n, "isolate")))
            self.assertTrue(has_rainbow_path(n, rotate_family(n, "twin")))
            self.assertTrue(is_rainbow_hamiltonian_connected(
                n, rotate_family(n, "pendant")))


class TestWeakMembers(unittest.TestCase):
    def test_one_weak(self):
        for n in (3, 4):
            self.assertFalse(has_rainbow_path(
                n, weak_member_system(n, [0])))
            mem = weak_member_system(n, [1])
            self.assertTrue(has_rainbow_path(n, mem))
            cm = connectivity_matrix(n, mem)
            failing = [(x, y) for x in range(n) for y in range(n)
                       if not cm[x][y]]
            self.assertEqual(failing, [(0, 0)])
            matching = mask_of_edges(n, [(x, x) for x in range(n)])
            self.assertTrue(is_rainbow_hamiltonian_connected(
                n, weak_member_system(n, [matching])))

    def test_two_weak_same_edge(self):
        for n in (3, 4):
            self.assertFalse(has_rainbow_path(
                n, weak_member_system(n, [1, 1])))
            self.assertTrue(has_rainbow_path(
                n, weak_member_system(n, [1, 2])))


class TestIdenticalN4(unittest.TestCase):
    def test_missing3_hamconn_failures_are_pendant(self):
        failures = []
        for miss in combinations(range(16), 3):
            g = complete(4)
            for e in miss:
                g &= ~(1 << e)
            if not is_rainbow_hamiltonian_connected(4, identical(4, g)):
                failures.append(miss)
        self.assertEqual(len(failures), 32)
        for miss in failures:
            rows = [sum(1 for e in miss if e // 4 == x) for x in range(4)]
            cols = [sum(1 for e in miss if e % 4 == y) for y in range(4)]
            self.assertEqual(max(rows + cols), 3)

    def test_missing4_path_failures_are_isolate(self):
        failures = 0
        for miss in combinations(range(16), 4):
            g = complete(4)
            for e in miss:
                g &= ~(1 << e)
            if not has_rainbow_path(4, identical(4, g)):
                failures += 1
        self.assertEqual(failures, 8)


class TestCegis(unittest.TestCase):
    def test_n4_conn_above_threshold_none(self):
        sols, nodes = cegis_search(4, 2, start=0, end=4, fix_first=True)
        self.assertEqual(sols, [])
        self.assertGreater(nodes, 1000)

    def test_n4_path_at_threshold_found(self):
        sols, _ = cegis_search(4, 4, fix_first=True)
        self.assertEqual(len(sols), 1)
        masks = missing_masks(sols[0], 4)
        self.assertFalse(has_rainbow_path(
            4, system_from_missing(4, masks)))


if __name__ == "__main__":
    unittest.main()
