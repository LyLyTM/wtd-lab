"""Benchmark / exact-enumeration tables for wtd-lab.

Reproduces Wang-Yao (arXiv:2612.27999) Tables 1-2 by two independent
enumerations and probes the proof mechanisms (Lemma 1, Lemma 2,
Proposition 1) plus relaxation of each hypothesis.
Run: python3 benchmarks/bench_wtd.py
"""
import itertools
import random
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from wtd_lab.core import *  # noqa: E402


def table(title):
    print(f"\n=== {title} ===")


def main():
    t_start = time.time()

    table("1. Enumeration I: triangulations -> spanning subgraphs delta>=3")
    t0 = time.time()
    res = enumeration_triangulation(8)
    print("n  triangulations  labelled_d3  d3_classes(conn)  WTD(2)  paper")
    for n in range(4, 9):
        conn = [g for g in res[n]["delta3_classes"] if is_connected(g)]
        print(n, res[n]["triangulations"], res[n]["labelled_delta3"],
              f"{len(res[n]['delta3_classes'])}({len(conn)})",
              len(res[n]["wtd2_classes"]), TABLE1[n])
        assert len(conn) == TABLE1[n][1]
        assert len(res[n]["wtd2_classes"]) == TABLE1[n][2]
    print(f"({time.time()-t0:.1f}s; n=8 extra class is disconnected 2K4)")

    table("2. Enumeration II: vertex addition + planarity (independent)")
    t0 = time.time()
    classes2 = enumeration_vertex_addition(8)
    print("n  connected_planar  delta>=3  WTD(2)  paper  agree_with_I")
    for n in range(4, 9):
        d3 = [g for g in classes2[n] if min(degrees(g)) >= 3]
        wtd = [g for g in d3 if wtd_k(g) == 2]
        agree = ({canonical_form(g) for g in wtd}
                 == {canonical_form(g) for g in res[n]["wtd2_classes"]})
        print(n, len(classes2[n]), len(d3), len(wtd), TABLE1[n], agree)
        assert (len(classes2[n]), len(d3), len(wtd)) == TABLE1[n]
        assert agree
    print(f"({time.time()-t0:.1f}s)")

    planar_d3 = {n: [g for g in classes2[n] if min(degrees(g)) >= 3]
                 for n in range(4, 9)}
    all_d3 = [g for n in range(4, 9) for g in planar_d3[n]]

    table("3. The 12 classes (paper Table 2, graph6)")
    print("name  g6      m  degseq            delta tau(D) |dom| #minTDS |Aut| F-types in D")
    for name, g6 in TABLE2:
        g = graph6_decode(g6)
        types = "+".join(k for k, v in lemma2_types(d_graph(g)).items() if v)
        print(name, g6, len(edges_of(g)), degree_sequence(g),
              min(degrees(g)), vertex_cover_number(d_graph(g)),
              len(dominating_edges(g)), len(minimal_tds(g)),
              automorphism_count(g), types)
        assert wtd_k(g) == 2 and is_planar(g)

    table("4. Lemma 1: tau(D(G)) = delta(G) for WTD(2); slack otherwise")
    groups = [
        ("WTD(2)", [g for g in all_d3 if wtd_k(g) == 2]),
        ("gamma_t=2, not WTD",
         [g for g in all_d3 if gamma_t(g) == 2 and wtd_k(g) != 2]),
        ("gamma_t>2 (D empty)", [g for g in all_d3 if gamma_t(g) > 2]),
    ]
    for label, gs in groups:
        diffs = Counter(min(degrees(g)) - vertex_cover_number(d_graph(g))
                        for g in gs)
        print(label, len(gs), "delta-tau(D):", dict(sorted(diffs.items())))

    table("5. Lemma 2: tau(H)>=3 => H contains 3K2 / K3+K2 / K4 / C5")
    for n in range(4, 7):
        pairs = list(itertools.combinations(range(n), 2))
        tot = bad = 0
        crit = Counter()
        for mask in range(1 << len(pairs)):
            g = adj_from_edges(n, [pairs[i] for i in range(len(pairs))
                                   if mask >> i & 1])
            if vertex_cover_number(g) >= 3:
                tot += 1
                types = lemma2_types(g)
                if not any(types.values()):
                    bad += 1
                if vertex_cover_number(g) == 3 and tau_critical(g):
                    crit[tuple(k for k, v in types.items() if v)] += 1
        print(f"n={n} labelled tau>=3: {tot}, no F-type: {bad}, "
              f"tau-critical(tau=3) labelled: {sum(crit.values())} "
              f"{dict(crit)}")
        assert bad == 0

    table("6. Proposition 1: planar + tau(D)>=3 => n<=8 (sharpness by n)")
    for n in range(4, 9):
        gs = [g for g in planar_d3[n]
              if vertex_cover_number(d_graph(g)) >= 3]
        wtd = [g for g in gs if wtd_k(g) == 2]
        print(f"n={n}: tau(D)>=3 classes {len(gs)}/{len(planar_d3[n])}, "
              f"WTD(2) among them {len(wtd)}, "
              f"edge counts {sorted(len(edges_of(g)) for g in gs)}")
    g = prism_face_centres()
    print("prism+face centres: n=8 m=15 tau(D)="
          f"{vertex_cover_number(d_graph(g))} WTD={wtd_k(g)} "
          f"minimal sizes {dict(minimal_tds_sizes(g))} "
          "(Prop.1 alone does not give uniqueness)")

    table("7. Minimal-TDS size spectrum, planar delta>=3 classes")
    for n in range(4, 9):
        print(f"n={n} gamma_t {dict(sorted(Counter(gamma_t(g) for g in planar_d3[n]).items()))} "
              f"Gamma_t {dict(sorted(Counter(gamma_t_upper(g) for g in planar_d3[n]).items()))} "
              f"WTD(k) {dict(Counter(wtd_k(g) for g in planar_d3[n]))}")
    for g in all_d3:
        if wtd_k(g) not in (None, 2):
            print("  well-totally-dominated, k>2:", wtd_k(g), "n=", len(g),
                  graph6_encode(g), degree_sequence(g))

    table("8. D(G) structure when gamma_t=2 (planar, delta>=3)")
    g2 = [g for g in all_d3 if gamma_t(g) == 2]
    print("classes", len(g2),
          "tau-nu gap", dict(Counter(
              vertex_cover_number(d_graph(g)) - matching_number(d_graph(g))
              for g in g2)),
          "D(G)=G", sum(1 for g in g2 if d_graph(g) == g),
          "components of D", dict(sorted(Counter(
              len(components(d_graph(g))) for g in g2).items())))
    ratios = [len(dominating_edges(g)) / len(edges_of(g)) for g in g2]
    print(f"dominating-edge fraction min {min(ratios):.3f} "
          f"max {max(ratios):.3f}")

    table("9. Lemma-2 F-types inside D(G), planar tau(D)>=3 classes")
    gs = [g for g in all_d3 if vertex_cover_number(d_graph(g)) >= 3]
    for types, c in Counter(
            tuple(k for k, v in lemma2_types(d_graph(g)).items() if v)
            for g in gs).most_common():
        print(" ", "+".join(types), c)

    table("10. Relaxing each hypothesis")
    for m in [5, 7, 9, 12]:
        g = wheel(m)
        print(f"wheel rim {m}: planar delta=3 gamma_t=2, minimal sizes "
              f"{dict(sorted(minimal_tds_sizes(g).items()))}, tau(D)=1")
    for m in [2, 5, 20]:
        g = book(m)
        print(f"book m={m}: planar delta=2 WTD(2) n={len(g)} tau(D)=2")
    for a, b in [(3, 3), (3, 7), (4, 4)]:
        g = complete_bipartite(a, b)
        print(f"K_{a},{b}: nonplanar delta={min(degrees(g))} WTD(2)")
    print("K_n WTD(2) for n=4..10:",
          [wtd_k(complete(n)) for n in range(4, 11)])

    table("11. Planar WTD(2) classes by minimum degree (all connected)")
    for n in range(4, 9):
        c = Counter(min(degrees(g)) for g in classes2[n] if wtd_k(g) == 2)
        print(f"n={n}: {dict(sorted(c.items()))} of {len(classes2[n])} classes")

    table("12. Sensitivity of the 12 classes")
    for name, g6 in TABLE2:
        g = graph6_decode(g6)
        es = edges_of(g)
        del_wtd = sum(1 for e in es if wtd_k(delete_edge(g, e)) == 2)
        del_both = sum(1 for e in es
                       if wtd_k(delete_edge(g, e)) == 2
                       and min(degrees(delete_edge(g, e))) >= 3)
        nonedges = [(i, j) for i, j in itertools.combinations(range(len(g)), 2)
                    if not (g[i] >> j & 1)]
        add_planar = [e for e in nonedges if is_planar(add_edge(g, e))]
        add_wtd = sum(1 for e in add_planar
                      if wtd_k(add_edge(g, e)) == 2)
        vdel = Counter(wtd_k(delete_vertex(g, v)) for v in range(len(g)))
        print(f"{name}: delete edge keeps WTD(2) {del_wtd}/{len(es)} "
              f"(and delta>=3: {del_both}), add planar edge "
              f"{add_wtd}/{len(add_planar)}, delete vertex {dict(vdel)}")

    table("13. Bipartite planar bound m<=2n-4 (Lemma 3 engine) + greedy")
    for n in range(4, 9):
        bip = [g for g in classes2[n] if is_bipartite(g)]
        mx = max(len(edges_of(g)) for g in bip)
        print(f"n={n}: bipartite planar classes {len(bip)}, max m {mx}, "
              f"2n-4 {2*n-4}, attaining "
              f"{sum(1 for g in bip if len(edges_of(g)) == 2*n-4)}")
        assert mx == 2 * n - 4
    gaps = Counter(bin(greedy_total_domination(g)).count("1") - gamma_t(g)
                   for g in all_d3)
    gaps20 = Counter(
        min(bin(greedy_total_domination(g, random.Random(s))).count("1")
            for s in range(20)) - gamma_t(g) for g in all_d3)
    print("greedy gap over gamma_t (443 classes):", dict(sorted(gaps.items())),
          " best-of-20 randomised:", dict(sorted(gaps20.items())))

    table("14. Random planar (stacked triangulation) vs G(n,p)")
    for n in [8, 12, 16, 24]:
        rng = random.Random(42)
        tot = g2c = wtd = tau3 = 0
        gam = []
        for _ in range(200):
            g = stacked_triangulation(n, rng)
            tot += 1
            gt = gamma_t_exact(g)
            gam.append(gt)
            g2c += gt == 2
            wtd += is_wtd2_fast(g)
            tau3 += vertex_cover_number(d_graph(g)) >= 3
        print(f"stacked n={n}: gamma_t=2 {g2c}/{tot}, WTD(2) {wtd}, "
              f"tau(D)>=3 {tau3}, mean gamma_t {sum(gam)/len(gam):.2f}")
    for n, p in [(12, 0.4), (16, 0.35), (24, 0.3)]:
        rng = random.Random(5)
        tot = g2c = wtd = 0
        for _ in range(300):
            g = random_graph(n, p, rng)
            if min(degrees(g)) < 3:
                continue
            tot += 1
            g2c += gamma_t_exact(g) == 2
            wtd += is_wtd2_fast(g)
        print(f"G({n},{p}) delta>=3: {tot} samples, gamma_t=2 {g2c}, "
              f"WTD(2) {wtd}")

    table("15. Oracle agreement / timing")
    assert all(gamma_t_exact(g) == gamma_t(g) for g in all_d3)
    assert all(is_wtd2_fast(g) == (wtd_k(g) == 2) for g in all_d3)
    assert all(is_wtd2_via_pairs(g) == (wtd_k(g) == 2) for g in all_d3)
    print("gamma_t_exact / is_wtd2_fast / pairs test agree on all "
          f"{len(all_d3)} planar delta>=3 classes")
    rng = random.Random(7)
    bad = 0
    t0 = time.time()
    for _ in range(60):
        g = random_graph(rng.choice([6, 7]), rng.choice([0.3, 0.5, 0.7]), rng)
        bad += is_planar(g) != is_planar_dmp(g)
    print(f"Kuratowski vs DMP planarity: 60 random graphs, mismatches {bad} "
          f"({time.time()-t0:.1f}s)")
    assert bad == 0
    print(f"\ntotal {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
