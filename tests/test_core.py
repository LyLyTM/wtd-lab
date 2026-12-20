import itertools
import random
import unittest
from collections import Counter

from wtd_lab.core import *


class TestGraph6AndTable2(unittest.TestCase):
    def test_table2_roundtrip_and_properties(self):
        self.assertEqual(len(TABLE2), 12)
        for name, g6 in TABLE2:
            g = graph6_decode(g6)
            self.assertEqual(graph6_encode(g), g6, name)
            self.assertEqual(wtd_k(g), 2, name)
            self.assertGreaterEqual(min(degrees(g)), 3, name)
            self.assertTrue(is_planar(g), name)
            # Lemma 1: tau(D(G)) = delta(G)
            self.assertEqual(vertex_cover_number(d_graph(g)),
                             min(degrees(g)), name)
            # minimal TDS are exactly the dominating pairs
            self.assertEqual(len(minimal_tds(g)),
                             len(dominating_edges(g)), name)

    def test_table2_orders(self):
        counts = Counter(len(graph6_decode(g6)) for _, g6 in TABLE2)
        self.assertEqual(counts, {4: 1, 5: 2, 6: 5, 7: 3, 8: 1})

    def test_extremal_gstar(self):
        g = extremal_gstar()
        self.assertTrue(isomorphic(g, graph6_decode(TABLE2[-1][1])))
        self.assertEqual(degree_sequence(g), (3, 3, 3, 3, 6, 6, 6, 6))
        self.assertEqual(len(edges_of(g)), 18)
        # dominating edges form K4 on U, isolated p_u in D(G)
        self.assertEqual(sorted(dominating_edges(g)),
                         list(itertools.combinations(range(4), 2)))
        self.assertEqual(automorphism_count(g), 24)


class TestTotalDomination(unittest.TestCase):
    def test_minimal_tds_two_methods_random(self):
        rng = random.Random(11)
        for _ in range(120):
            n = rng.choice([5, 6, 7, 8])
            g = random_graph(n, rng.choice([0.3, 0.5, 0.7]), rng)
            if any(a == 0 for a in g):
                continue
            self.assertEqual(sorted(minimal_tds_hitting(g)),
                             sorted(minimal_tds_bruteforce(g)))

    def test_wtd2_three_tests_agree(self):
        rng = random.Random(12)
        for _ in range(150):
            n = rng.choice([5, 6, 7, 8])
            g = random_graph(n, rng.choice([0.3, 0.5, 0.7]), rng)
            if any(a == 0 for a in g):
                continue
            expected = wtd_k(g) == 2
            self.assertEqual(is_wtd2_via_pairs(g), expected)
            self.assertEqual(is_wtd2_fast(g), expected)

    def test_gamma_exact_vs_bruteforce(self):
        rng = random.Random(13)
        for _ in range(80):
            n = rng.choice([8, 10, 12])
            g = random_graph(n, 0.35, rng)
            if any(a == 0 for a in g):
                continue
            self.assertEqual(gamma_t_exact(g), gamma_t(g))

    def test_private_neighbours_characterise_minimal(self):
        rng = random.Random(14)
        for _ in range(60):
            g = random_graph(7, 0.5, rng)
            if any(a == 0 for a in g):
                continue
            minimal = set(minimal_tds(g))
            for s in total_dominating_sets(g):
                priv = private_neighbours(g, s)
                self.assertEqual(s in minimal,
                                 all(priv[v] for v in priv))

    def test_families(self):
        for n in range(4, 10):
            self.assertEqual(wtd_k(complete(n)), 2)
        for a, b in [(2, 2), (2, 5), (3, 3), (3, 7)]:
            self.assertEqual(wtd_k(complete_bipartite(a, b)), 2)
        # paper's examples: wheel gamma_t=2 but not WTD; book delta=2 WTD(2)
        for m in range(5, 11):
            g = wheel(m)
            self.assertEqual(gamma_t(g), 2)
            self.assertIsNone(wtd_k(g))
            self.assertEqual(vertex_cover_number(d_graph(g)), 1)
        for m in [2, 3, 5, 10]:
            g = book(m)
            self.assertEqual(wtd_k(g), 2)
            self.assertEqual(min(degrees(g)), 2)
            self.assertTrue(is_planar(g))
        self.assertEqual(wtd_k(cube()), 4)
        self.assertEqual(wtd_k(cycle(5)), 3)
        self.assertEqual(wtd_k(path(4)), 2)

    def test_prism_face_centres_not_wtd(self):
        g = prism_face_centres()
        self.assertEqual(len(g), 8)
        self.assertEqual(len(edges_of(g)), 15)
        self.assertTrue(is_planar(g))
        self.assertGreaterEqual(vertex_cover_number(d_graph(g)), 3)
        self.assertIsNone(wtd_k(g))
        self.assertEqual(minimal_tds_sizes(g), Counter({2: 3, 4: 12}))

    def test_greedy_bounds(self):
        rng = random.Random(15)
        for _ in range(60):
            g = random_graph(10, 0.4, rng)
            if any(a == 0 for a in g):
                continue
            mask = greedy_total_domination(g)
            self.assertTrue(is_total_dominating(g, mask))
            self.assertGreaterEqual(bin(mask).count("1"), gamma_t(g))


class TestLemma2(unittest.TestCase):
    def test_types_examples(self):
        three_k2 = adj_from_edges(6, [(0, 1), (2, 3), (4, 5)])
        self.assertTrue(lemma2_types(three_k2)["3K2"])
        self.assertTrue(lemma2_types(cycle(5))["C5"])
        self.assertTrue(lemma2_types(complete(4))["K4"])
        tri_edge = adj_from_edges(5, [(0, 1), (1, 2), (0, 2), (3, 4)])
        self.assertTrue(lemma2_types(tri_edge)["K3+K2"])
        for g in [three_k2, cycle(5), complete(4), tri_edge]:
            self.assertEqual(vertex_cover_number(g), 3)
            self.assertTrue(tau_critical(g))

    def test_lemma2_all_graphs_n5(self):
        pairs = list(itertools.combinations(range(5), 2))
        for mask in range(1 << len(pairs)):
            g = adj_from_edges(5, [pairs[i] for i in range(len(pairs))
                                   if mask >> i & 1])
            if vertex_cover_number(g) >= 3:
                self.assertTrue(any(lemma2_types(g).values()))

    def test_konig_bipartite(self):
        rng = random.Random(16)
        for _ in range(60):
            a, b = rng.choice([(3, 4), (4, 4), (2, 6)])
            es = [(i, a + j) for i in range(a) for j in range(b)
                  if rng.random() < 0.5]
            g = adj_from_edges(a + b, es)
            self.assertEqual(vertex_cover_number(g), matching_number(g))


class TestPlanarity(unittest.TestCase):
    def test_known_graphs(self):
        self.assertFalse(is_planar(complete(5)))
        self.assertFalse(is_planar(complete_bipartite(3, 3)))
        self.assertFalse(is_planar(petersen()))
        self.assertTrue(is_planar(cube()))
        self.assertTrue(is_planar(extremal_gstar()))
        self.assertTrue(is_planar(wheel(9)))
        self.assertTrue(is_planar(complete_bipartite(2, 7)))
        # subdivided K3,3 and K5
        sub33 = adj_from_edges(7, [(0, 3), (0, 4), (0, 5), (1, 3), (1, 4),
                                   (1, 6), (6, 5), (2, 3), (2, 4), (2, 5)])
        self.assertFalse(is_planar(sub33))

    def test_kuratowski_vs_dmp_random(self):
        rng = random.Random(17)
        for _ in range(80):
            n = rng.choice([6, 7])
            g = random_graph(n, rng.choice([0.3, 0.5, 0.7]), rng)
            self.assertEqual(is_planar(g), is_planar_dmp(g))

    def test_stacked_triangulation_planar(self):
        rng = random.Random(18)
        for n in [8, 12, 20]:
            g = stacked_triangulation(n, rng)
            self.assertEqual(len(edges_of(g)), 3 * n - 6)
            self.assertGreaterEqual(min(degrees(g)), 3)
            # planarity by construction; Kuratowski agrees at n=8
            if n == 8:
                self.assertTrue(is_planar(g))


class TestEnumeration(unittest.TestCase):
    def test_triangulation_counts(self):
        tris = triangulation_classes(8)
        self.assertEqual({n: len(tris[n]) for n in tris},
                         {4: 1, 5: 1, 6: 2, 7: 5, 8: 14})
        for n, face_sets in tris.items():
            for faces in face_sets:
                g = faces_to_graph(faces, n)
                self.assertEqual(len(edges_of(g)), 3 * n - 6)
                self.assertEqual(len(faces), 2 * n - 4)

    def test_enumeration_triangulation_upto7(self):
        res = enumeration_triangulation(7)
        for n in range(4, 8):
            conn = [g for g in res[n]["delta3_classes"] if is_connected(g)]
            self.assertEqual(len(conn), TABLE1[n][1], n)
            self.assertEqual(len(res[n]["wtd2_classes"]), TABLE1[n][2], n)

    def test_enumeration_vertex_addition_upto7(self):
        classes = enumeration_vertex_addition(7)
        for n in range(4, 8):
            self.assertEqual(len(classes[n]), TABLE1[n][0], n)
            d3 = [g for g in classes[n] if min(degrees(g)) >= 3]
            self.assertEqual(len(d3), TABLE1[n][1], n)
            self.assertEqual(len([g for g in d3 if wtd_k(g) == 2]),
                             TABLE1[n][2], n)

    def test_spanning_subgraphs_delta3_k4(self):
        subs = spanning_subgraphs_delta3(complete(4))
        self.assertEqual(subs, [complete(4)])


class TestIsomorphism(unittest.TestCase):
    def test_canonical_permutation_invariant(self):
        rng = random.Random(19)
        for _ in range(50):
            n = rng.choice([6, 7, 8])
            g = random_graph(n, 0.5, rng)
            perm = list(range(n))
            rng.shuffle(perm)
            h = adj_from_edges(n, [(perm[i], perm[j])
                                   for i, j in edges_of(g)])
            self.assertTrue(isomorphic(g, h))
            self.assertEqual(canonical_form(g), canonical_form(h))

    def test_non_isomorphic(self):
        self.assertFalse(isomorphic(cube(), extremal_gstar()))
        self.assertFalse(isomorphic(cycle(6), complete_bipartite(3, 3)))

    def test_dedup_classes(self):
        graphs = [complete(4), complete(4), cycle(4), path(4)]
        self.assertEqual(len(dedup_classes(graphs)), 3)

    def test_sensitivity_of_twelve(self):
        # deleting any single vertex of any of the 12 keeps WTD(2);
        # adding any planar edge keeps WTD(2)
        for name, g6 in TABLE2:
            g = graph6_decode(g6)
            for v in range(len(g)):
                self.assertEqual(wtd_k(delete_vertex(g, v)), 2, name)
            for i, j in itertools.combinations(range(len(g)), 2):
                if not (g[i] >> j & 1) and is_planar(add_edge(g, (i, j))):
                    self.assertEqual(wtd_k(add_edge(g, (i, j))), 2, name)


if __name__ == "__main__":
    unittest.main()
