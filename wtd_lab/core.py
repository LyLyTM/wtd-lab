"""Exact small-scale simulation of planar well-totally-dominated graphs.

Reference: Zixuan Wang, Wei Yao, "Planar well-totally-dominated graphs with
total domination number two and minimum degree at least three",
arXiv:2612.27999 (submitted 17 Dec 2026).

Graphs are tuples of adjacency bitmasks (simple, undirected, no loops).
Everything is exact enumeration / backtracking; standard library only.
"""
from __future__ import annotations

import itertools
import random
from collections import Counter, deque

# ---------------------------------------------------------------- basics


def adj_from_edges(n, edges):
    adj = [0] * n
    for i, j in edges:
        if i == j:
            raise ValueError("loop")
        adj[i] |= 1 << j
        adj[j] |= 1 << i
    return tuple(adj)


def edges_of(adj):
    return [(i, j) for i in range(len(adj)) for j in range(i + 1, len(adj))
            if adj[i] >> j & 1]


def degrees(adj):
    return [bin(a).count("1") for a in adj]


def degree_sequence(adj):
    return tuple(sorted(degrees(adj)))


def neighbours(adj, v):
    return [u for u in range(len(adj)) if adj[v] >> u & 1]


def components(adj, verts=None):
    rest = set(range(len(adj))) if verts is None else set(verts)
    comps = []
    while rest:
        s = rest.pop()
        comp = {s}
        stack = [s]
        while stack:
            v = stack.pop()
            for u in list(rest):
                if adj[v] >> u & 1:
                    rest.remove(u)
                    comp.add(u)
                    stack.append(u)
        comps.append(comp)
    return comps


def is_connected(adj):
    return len(components(adj)) <= 1


def induced(adj, verts):
    verts = sorted(verts)
    pos = {v: i for i, v in enumerate(verts)}
    return adj_from_edges(len(verts),
                          [(pos[i], pos[j]) for i, j in edges_of(adj)
                           if i in pos and j in pos])


def delete_vertex(adj, v):
    return induced(adj, [u for u in range(len(adj)) if u != v])


def delete_edge(adj, e):
    i, j = e
    adj = list(adj)
    adj[i] &= ~(1 << j)
    adj[j] &= ~(1 << i)
    return tuple(adj)


def add_edge(adj, e):
    i, j = e
    adj = list(adj)
    adj[i] |= 1 << j
    adj[j] |= 1 << i
    return tuple(adj)


def complement(adj):
    n = len(adj)
    full = (1 << n) - 1
    return tuple(full ^ adj[v] ^ (1 << v) for v in range(n))


def is_bipartite(adj):
    n = len(adj)
    colour = [-1] * n
    for s in range(n):
        if colour[s] >= 0:
            continue
        colour[s] = 0
        dq = deque([s])
        while dq:
            v = dq.popleft()
            for u in neighbours(adj, v):
                if colour[u] < 0:
                    colour[u] = colour[v] ^ 1
                    dq.append(u)
                elif colour[u] == colour[v]:
                    return False
    return True


def triangles(adj):
    n = len(adj)
    return [t for t in itertools.combinations(range(n), 3)
            if all(adj[a] >> b & 1 for a, b in itertools.combinations(t, 2))]


def girth(adj):
    n = len(adj)
    best = None
    for s in range(n):
        dist = {s: 0}
        parent = {s: -1}
        dq = deque([s])
        while dq:
            v = dq.popleft()
            for u in neighbours(adj, v):
                if u not in dist:
                    dist[u] = dist[v] + 1
                    parent[u] = v
                    dq.append(u)
                elif parent[v] != u and parent[u] != v:
                    c = dist[v] + dist[u] + 1
                    if best is None or c < best:
                        best = c
    return best


# ---------------------------------------------------------------- graph6


def graph6_decode(s):
    data = [ord(c) - 63 for c in s.strip()]
    if not data:
        raise ValueError("empty graph6")
    n = data[0]
    if n == 63:
        raise ValueError("large graph6 not supported")
    bits = []
    for d in data[1:]:
        for k in range(5, -1, -1):
            bits.append(d >> k & 1)
    edges = []
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if idx < len(bits) and bits[idx]:
                edges.append((i, j))
            idx += 1
    return adj_from_edges(n, edges)


def graph6_encode(adj):
    n = len(adj)
    if n >= 63:
        raise ValueError("large graph6 not supported")
    bits = []
    for j in range(1, n):
        for i in range(j):
            bits.append(adj[i] >> j & 1)
    while len(bits) % 6:
        bits.append(0)
    out = [chr(n + 63)]
    for k in range(0, len(bits), 6):
        v = 0
        for b in bits[k:k + 6]:
            v = v << 1 | b
        out.append(chr(v + 63))
    return "".join(out)


# Table 2 of the paper: the 12 classes, graph6 representatives.
TABLE2 = [
    ("G4,1", "C~"),
    ("G5,1", "D]{"),
    ("G5,2", "D^{"),
    ("G6,1", "EL~w"),
    ("G6,2", "E]]w"),
    ("G6,3", "E]~o"),
    ("G6,4", "Ebnw"),
    ("G6,5", "Ek]w"),
    ("G7,1", "FBn^w"),
    ("G7,2", "FEx|w"),
    ("G7,3", "FJn^W"),
    ("G8,1", "G?]}~["),
]

# Table 1 of the paper: connected planar / delta>=3 / WTD(2) class counts.
TABLE1 = {4: (6, 1, 1), 5: (20, 2, 2), 6: (99, 9, 5),
          7: (646, 46, 3), 8: (5974, 385, 1)}


# ---------------------------------------------------------------- families


def complete(n):
    return adj_from_edges(n, itertools.combinations(range(n), 2))


def complete_bipartite(a, b):
    return adj_from_edges(a + b, [(i, a + j) for i in range(a)
                                  for j in range(b)])


def cycle(n):
    return adj_from_edges(n, [(i, (i + 1) % n) for i in range(n)])


def path(n):
    return adj_from_edges(n, [(i, i + 1) for i in range(n - 1)])


def wheel(m):
    """Hub 0 joined to rim cycle 1..m (paper's gamma_t=2, not WTD example)."""
    es = [(0, i) for i in range(1, m + 1)]
    es += [(i, i % m + 1) for i in range(1, m + 1)]
    return adj_from_edges(m + 1, es)


def book(m):
    """Edge ab plus m independent vertices joined to both (delta=2, WTD(2))."""
    es = [(0, 1)]
    for v in range(2, m + 2):
        es += [(0, v), (1, v)]
    return adj_from_edges(m + 2, es)


def petersen():
    es = [(i, (i + 1) % 5) for i in range(5)]
    es += [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    es += [(i, 5 + i) for i in range(5)]
    return adj_from_edges(10, es)


def cube():
    return adj_from_edges(8, [(i, i ^ (1 << k)) for i in range(8)
                              for k in range(3) if i < i ^ (1 << k)])


def prism():
    es = [(i, (i + 1) % 3) for i in range(3)]
    es += [(3 + i, 3 + (i + 1) % 3) for i in range(3)]
    es += [(i, 3 + i) for i in range(3)]
    return adj_from_edges(6, es)


def extremal_gstar():
    """K4 on U={0,1,2,3}; p_u = 4+u joined to U\\{u} (unique order-8 graph)."""
    es = list(itertools.combinations(range(4), 2))
    for u in range(4):
        for v in range(4):
            if v != u:
                es.append((v, 4 + u))
    return adj_from_edges(8, es)


def prism_face_centres():
    """Triangular prism + a vertex in each triangular face (paper: tau>=3,
    order 8, 15 edges, but not WTD(2))."""
    base = prism()
    es = edges_of(base)
    for centre, tri in ((6, (0, 1, 2)), (7, (3, 4, 5))):
        es += [(centre, v) for v in tri]
    return adj_from_edges(8, es)


def random_graph(n, p, rng):
    return adj_from_edges(n, [(i, j) for i, j in itertools.combinations(range(n), 2)
                              if rng.random() < p])


# ------------------------------------------------------- total domination


def covered_by(adj, mask):
    cov = 0
    m = mask
    while m:
        lsb = m & -m
        cov |= adj[lsb.bit_length() - 1]
        m ^= lsb
    return cov


def is_total_dominating(adj, mask):
    return covered_by(adj, mask) == (1 << len(adj)) - 1


def total_dominating_sets(adj):
    n = len(adj)
    return [s for s in range(1 << n) if is_total_dominating(adj, s)]


def minimal_tds_bruteforce(adj):
    tds = total_dominating_sets(adj)
    return [s for s in tds
            if not any(t != s and t & s == t for t in tds)]


def minimal_tds_hitting(adj):
    """Paper's second test: minimal sets meeting every open neighbourhood,
    built one neighbourhood at a time, discarding strict supersets."""
    family = {0}
    for v in range(len(adj)):
        nb = adj[v]
        new = set()
        for s in family:
            if s & nb:
                new.add(s)
            else:
                m = nb
                while m:
                    lsb = m & -m
                    new.add(s | lsb)
                    m ^= lsb
        family = {s for s in new
                  if not any(t != s and t & s == t for t in new)}
    return sorted(family)


def minimal_tds(adj):
    return minimal_tds_hitting(adj)


def gamma_t(adj):
    """Total domination number; None if an isolated vertex exists."""
    if any(a == 0 for a in adj):
        return None
    n = len(adj)
    for k in range(1, n + 1):
        for comb in itertools.combinations(range(n), k):
            mask = sum(1 << v for v in comb)
            if is_total_dominating(adj, mask):
                return k
    return None


def gamma_t_upper(adj):
    """Upper total domination number: largest minimal TDS size."""
    if any(a == 0 for a in adj):
        return None
    return max(bin(s).count("1") for s in minimal_tds(adj))


def minimal_tds_sizes(adj):
    return Counter(bin(s).count("1") for s in minimal_tds(adj))


def is_well_totally_dominated(adj):
    if any(a == 0 for a in adj):
        return False
    return len(minimal_tds_sizes(adj)) == 1


def wtd_k(adj):
    """k if adj in WTD(k), else None."""
    if any(a == 0 for a in adj):
        return None
    sizes = minimal_tds_sizes(adj)
    if len(sizes) == 1:
        return next(iter(sizes))
    return None


def dominating_edges(adj):
    """Edges whose two endpoints totally dominate G."""
    n = len(adj)
    full = (1 << n) - 1
    return [(i, j) for i, j in edges_of(adj) if adj[i] | adj[j] == full]


def d_graph(adj):
    """D(G): spanning subgraph of dominating edges."""
    return adj_from_edges(len(adj), dominating_edges(adj))


def is_wtd2_via_pairs(adj):
    """Paper's first test: some dominating pair, and every TDS contains one."""
    pairs = [(1 << i) | (1 << j) for i, j in dominating_edges(adj)]
    if not pairs:
        return False
    return all(any(s & p == p for p in pairs)
               for s in total_dominating_sets(adj))


def private_neighbours(adj, mask):
    """For each v in mask, vertices whose only neighbour in mask is v."""
    out = {}
    for v in range(len(adj)):
        if mask >> v & 1:
            priv = 0
            for u in range(len(adj)):
                if adj[u] & mask == (1 << v):
                    priv |= 1 << u
            out[v] = priv
    return out


# ------------------------------------------------- vertex cover / matching


def vertex_cover_number(adj):
    es = edges_of(adj)
    if not es:
        return 0
    n = len(adj)
    for k in range(n + 1):
        for comb in itertools.combinations(range(n), k):
            cover = set(comb)
            if all(i in cover or j in cover for i, j in es):
                return k
    return n


def matching_number(adj):
    es = edges_of(adj)
    best = 0

    def bt(idx, used, size):
        nonlocal best
        if idx == len(es):
            best = max(best, size)
            return
        if size + (len(es) - idx) <= best:
            return
        bt(idx + 1, used, size)
        i, j = es[idx]
        if not (used >> i & 1) and not (used >> j & 1):
            bt(idx + 1, used | (1 << i) | (1 << j), size + 1)

    bt(0, 0, 0)
    return best


def tau_critical(adj):
    """tau(H) >= 1 and deleting any edge lowers tau."""
    t = vertex_cover_number(adj)
    if t == 0:
        return False
    return all(vertex_cover_number(delete_edge(adj, e)) == t - 1
               for e in edges_of(adj))


def contains_3k2(adj):
    return matching_number(adj) >= 3


def contains_triangle_plus_edge(adj):
    es = edges_of(adj)
    for tri in triangles(adj):
        rest = [e for e in es if not (set(e) & set(tri))]
        if rest:
            return True
    return False


def contains_k4(adj):
    n = len(adj)
    return any(all(adj[a] >> b & 1
                   for a, b in itertools.combinations(quad, 2))
               for quad in itertools.combinations(range(n), 4))


def contains_c5(adj):
    """A (not necessarily induced) 5-cycle as subgraph."""
    n = len(adj)
    for verts in itertools.permutations(range(n), 5):
        if verts[0] != min(verts) or verts[1] > verts[4]:
            continue
        if all(adj[verts[i]] >> verts[(i + 1) % 5] & 1 for i in range(5)):
            return True
    return False


def lemma2_types(adj):
    """Which of Lemma 2's four graphs appear as subgraphs of adj."""
    return {
        "3K2": contains_3k2(adj),
        "K3+K2": contains_triangle_plus_edge(adj),
        "K4": contains_k4(adj),
        "C5": contains_c5(adj),
    }


# ------------------------------------------------------- isomorphism


def wl_colours(adj):
    n = len(adj)
    col = degrees(adj)
    for _ in range(n):
        sig = [(col[i], tuple(sorted(col[j] for j in neighbours(adj, i))))
               for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        new = [uniq[s] for s in sig]
        if len(set(new)) == len(set(col)):
            return new
        col = new
    return col


def _refine(adj, cells):
    """Ordered-partition refinement by neighbour counts into each cell."""
    cells = [list(c) for c in cells]
    changed = True
    while changed:
        changed = False
        new_cells = []
        for cell in cells:
            if len(cell) == 1:
                new_cells.append(cell)
                continue
            groups = {}
            for v in cell:
                key = tuple(sum(1 for u in c if adj[v] >> u & 1)
                            for c in cells)
                groups.setdefault(key, []).append(v)
            if len(groups) > 1:
                changed = True
            for key in sorted(groups):
                new_cells.append(groups[key])
        cells = new_cells
    return cells


def canonical_form(adj):
    """Canonical encoding via refinement + individualisation backtracking."""
    n = len(adj)
    deg = degrees(adj)
    by_deg = {}
    for v in range(n):
        by_deg.setdefault(deg[v], []).append(v)
    cells0 = [by_deg[d] for d in sorted(by_deg)]

    def encode(order):
        bits = []
        for j in range(n):
            for i in range(j):
                bits.append(adj[order[i]] >> order[j] & 1)
        return tuple(bits)

    def search(cells):
        cells = _refine(adj, cells)
        if all(len(c) == 1 for c in cells):
            return encode([c[0] for c in cells])
        # branch on the smallest non-singleton cell (invariant choice)
        cell = min((c for c in cells if len(c) > 1), key=len)
        idx = cells.index(cell)
        best = None
        for v in cell:
            rest = [u for u in cell if u != v]
            branched = cells[:idx] + [[v], rest] + cells[idx + 1:]
            enc = search(branched)
            if best is None or enc < best:
                best = enc
        return best

    return (n, search(cells0))


def isomorphic(adj1, adj2):
    if len(adj1) != len(adj2):
        return False
    if degree_sequence(adj1) != degree_sequence(adj2):
        return False
    return canonical_form(adj1) == canonical_form(adj2)


def dedup_classes(graphs):
    """One representative per isomorphism class, in first-seen order."""
    seen = {}
    reps = []
    for g in graphs:
        key = canonical_form(g)
        if key not in seen:
            seen[key] = g
            reps.append(g)
    return reps


def automorphism_count(adj):
    n = len(adj)
    col = wl_colours(adj)
    order = sorted(range(n), key=lambda v: -degrees(adj)[v])
    cand = {v: [u for u in range(n) if col[u] == col[v]] for v in range(n)}
    count = 0
    mapping = {}
    used = set()

    def bt(k):
        nonlocal count
        if k == n:
            count += 1
            return
        v = order[k]
        for u in cand[v]:
            if u in used:
                continue
            if any((adj[v] >> w & 1) != (adj[u] >> uw & 1)
                   for w, uw in mapping.items()):
                continue
            mapping[v] = u
            used.add(u)
            bt(k + 1)
            del mapping[v]
            used.remove(u)

    bt(0)
    return count


# ------------------------------------------------------- planarity (DMP)


def _find_cycle(adj, verts):
    verts = set(verts)
    parent = {}

    def dfs(v, p, path):
        for u in verts:
            if not (adj[v] >> u & 1) or u == p:
                continue
            if u in path:
                return path[path.index(u):]
            if u not in parent:
                parent[u] = v
                r = dfs(u, v, path + [u])
                if r:
                    return r
        return None

    for s in verts:
        parent = {s: -1}
        r = dfs(s, -1, [s])
        if r:
            return r
    return None


def _paths_through(adj, comp, a, b):
    """Simple paths a..b whose internal vertices lie in comp (nonempty
    internal part required when comp is nonempty)."""
    res = []

    def dfs(v, path, seen):
        if v == b:
            if len(path) >= 2 and (not comp or len(path) >= 3):
                res.append(list(path))
            return
        for u in neighbours(adj, v):
            if u not in seen and (u == b or u in comp):
                seen.add(u)
                dfs(u, path + [u], seen)
                seen.remove(u)

    dfs(a, [a], {a})
    return res


def _planar_component(adj, comp):
    cyc = _find_cycle(adj, comp)
    if cyc is None:
        return True
    emb_v = set(cyc)
    emb_e = set()
    for i in range(len(cyc)):
        a, b = cyc[i], cyc[(i + 1) % len(cyc)]
        emb_e.add((min(a, b), max(a, b)))
    faces = [list(cyc), list(reversed(cyc))]
    all_edges = edges_of(adj)

    def bridges(emb_v, emb_e):
        out = []
        rest = [v for v in comp if v not in emb_v]
        for c in components(adj, rest):
            attach = {u for v in c for u in emb_v if adj[v] >> u & 1}
            out.append((c, attach))
        for i, j in all_edges:
            if i in emb_v and j in emb_v and (i, j) not in emb_e:
                out.append((set(), {i, j}))
        return out

    def rec(emb_v, emb_e, faces):
        br = bridges(emb_v, emb_e)
        for c, a in br:
            if c and len(a) <= 1:
                new_e = emb_e | {(i, j) for i, j in all_edges
                                 if i in c | a and j in c | a}
                return rec(emb_v | c, new_e, faces)
        if not br:
            return True
        best = None
        for c, a in br:
            feas = [f for f in faces if a <= set(f)]
            if not feas:
                return False
            if best is None or len(feas) < len(best[2]):
                best = (c, a, feas)
        c, a, feas = best
        for x, y in itertools.combinations(sorted(a), 2):
            for path in _paths_through(adj, c, x, y):
                for f in feas:
                    i, j = f.index(x), f.index(y)
                    p = path
                    if i > j:
                        i, j = j, i
                        p = list(reversed(path))
                    seg1 = f[i:j + 1]
                    seg2 = f[j:] + f[:i + 1]
                    internal = p[1:-1]
                    f1 = seg1 + list(reversed(internal))
                    f2 = seg2 + internal
                    new_faces = [g for g in faces if g is not f] + [f1, f2]
                    new_e = set(emb_e)
                    for k in range(len(p) - 1):
                        u, v = p[k], p[k + 1]
                        new_e.add((min(u, v), max(u, v)))
                    if rec(emb_v | set(p), new_e, new_faces):
                        return True
        return False

    return rec(emb_v, emb_e, faces)


def _assign_subdivision_paths(adj, missing, internal):
    """Assign pairwise internally-disjoint paths (internal vertices inside
    `internal`) to every missing branch pair. Exact backtracking."""
    options = []
    for a, b in missing:
        paths = []

        def dfs(v, seen_mask, used_mask):
            for u in neighbours(adj, v):
                if u == b and used_mask:
                    paths.append(used_mask)
                elif u in internal and not (seen_mask >> u & 1):
                    dfs(u, seen_mask | (1 << u), used_mask | (1 << u))

        dfs(a, 1 << a, 0)
        if not paths:
            return False
        options.append(sorted(set(paths), key=lambda m: bin(m).count("1")))
    order = sorted(range(len(missing)), key=lambda i: len(options[i]))

    def bt(k, used):
        if k == len(order):
            return True
        for p in options[order[k]]:
            if not p & used and bt(k + 1, used | p):
                return True
        return False

    return bt(0, 0)


def has_kuratowski_subdivision(adj):
    """Exact K5 / K3,3 subdivision search. A missing branch pair needs a
    path with at least one internal vertex and internal vertices are
    disjoint, so #missing pairs <= #non-branch vertices prunes hard."""
    n = len(adj)
    # K5 subdivisions
    for branch in itertools.combinations(range(n), 5):
        missing = [(a, b) for a, b in itertools.combinations(branch, 2)
                   if not (adj[a] >> b & 1)]
        internal = [v for v in range(n) if v not in branch]
        if len(missing) <= len(internal) and \
                _assign_subdivision_paths(adj, missing, set(internal)):
            return True
    # K3,3 subdivisions
    for six in itertools.combinations(range(n), 6):
        internal = [v for v in range(n) if v not in six]
        for left in itertools.combinations(six, 3):
            if left[0] != six[0]:
                continue
            right = [v for v in six if v not in left]
            missing = [(a, b) for a in left for b in right
                       if not (adj[a] >> b & 1)]
            if len(missing) <= len(internal) and \
                    _assign_subdivision_paths(adj, missing, set(internal)):
                return True
    return False


def is_planar_dmp(adj):
    """Exact planarity via Demoucron-Malgrange-Pertuiset bridge embedding
    with backtracking over face/path choices (reference implementation,
    used to cross-check the Kuratowski test)."""
    n = len(adj)
    if n <= 4:
        return True
    m = len(edges_of(adj))
    if m > 3 * n - 6:
        return False
    if is_bipartite(adj) and n >= 3 and m > 2 * n - 4:
        return False
    return all(_planar_component(adj, comp) for comp in components(adj))


def is_planar(adj):
    """Exact planarity: Kuratowski subdivision search for n <= 12
    (fast at enumeration scale), DMP embedding above that."""
    n = len(adj)
    if n <= 4:
        return True
    m = len(edges_of(adj))
    if m > 3 * n - 6:
        return False
    if is_bipartite(adj) and m > 2 * n - 4:
        return False
    if n <= 12:
        return not has_kuratowski_subdivision(adj)
    return is_planar_dmp(adj)


# ------------------------------------------------------- triangulations


def _expand_triangulation(faces, n):
    """All sphere triangulations of order n+1 from one of order n by the
    paper's patch expansions E1/E2/E3 (replace a disk of 1-3 faces)."""
    out = []
    F = list(faces)
    for r in (1, 2, 3):
        for idxs in itertools.combinations(range(len(F)), r):
            patch = [F[i] for i in idxs]
            if r > 1:
                seen = {0}
                stack = [0]
                while stack:
                    a = stack.pop()
                    for b in range(r):
                        if b not in seen and len(set(patch[a]) & set(patch[b])) >= 2:
                            seen.add(b)
                            stack.append(b)
                if len(seen) < r:
                    continue
            verts = set().union(*[set(f) for f in patch])
            if len(verts) != r + 2:
                continue
            ec = Counter()
            for f in patch:
                for a, b in itertools.combinations(sorted(f), 2):
                    ec[(a, b)] += 1
            boundary = [e for e, c in ec.items() if c == 1]
            deg = Counter()
            for a, b in boundary:
                deg[a] += 1
                deg[b] += 1
            if any(deg[v] != 2 for v in verts):
                continue
            rest = [F[i] for i in range(len(F)) if i not in idxs]
            new_faces = rest + [tuple(sorted((a, b, n))) for a, b in boundary]
            out.append(tuple(sorted(new_faces)))
    return out


def triangulation_classes(max_n=8):
    """{n: [face sets]} one per isomorphism class, orders 4..max_n."""
    start = tuple(sorted([(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]))
    tris = {4: [start]}
    for n in range(4, max_n):
        cand = []
        for faces in tris[n]:
            cand.extend(_expand_triangulation(faces, n))
        kept = []
        seen = set()
        for faces in cand:
            g = faces_to_graph(faces, n + 1)
            key = canonical_form(g)
            if key not in seen:
                seen.add(key)
                kept.append(faces)
        tris[n + 1] = kept
    return tris


def faces_to_graph(faces, n):
    es = set()
    for f in faces:
        for a, b in itertools.combinations(sorted(f), 2):
            es.add((a, b))
    return adj_from_edges(n, es)


def spanning_subgraphs_delta3(adj):
    """All spanning subgraphs with minimum degree >= 3, by branching on
    edges and pruning deletions that would drop a degree below 3
    (the paper's first enumeration, step 2)."""
    n = len(adj)
    es = edges_of(adj)
    deg = degrees(adj)
    remaining = [0] * n
    for i, j in es:
        remaining[i] += 1
        remaining[j] += 1
    kept = []
    out = []

    def bt(idx, cur_deg, rem):
        if idx == len(es):
            if min(cur_deg) >= 3:
                out.append(adj_from_edges(n, kept))
            return
        i, j = es[idx]
        rem2 = list(rem)
        rem2[i] -= 1
        rem2[j] -= 1
        # keep edge
        cur_deg[i] += 1
        cur_deg[j] += 1
        kept.append((i, j))
        bt(idx + 1, cur_deg, rem2)
        kept.pop()
        cur_deg[i] -= 1
        cur_deg[j] -= 1
        # delete edge, only if both endpoints can still reach degree 3
        if cur_deg[i] + rem2[i] >= 3 and cur_deg[j] + rem2[j] >= 3:
            bt(idx + 1, cur_deg, rem2)

    bt(0, [0] * n, remaining)
    return out


def enumeration_triangulation(max_n=8):
    """Paper's first enumeration. Returns per order: triangulation count,
    labelled delta>=3 spanning subgraphs (unique), their classes,
    WTD(2) classes."""
    tris = triangulation_classes(max_n)
    result = {}
    for n in range(4, max_n + 1):
        labelled = {}
        for faces in tris[n]:
            g = faces_to_graph(faces, n)
            for sub in spanning_subgraphs_delta3(g):
                labelled.setdefault(sub, sub)
        classes = dedup_classes(list(labelled))
        wtd = [g for g in classes if wtd_k(g) == 2]
        result[n] = {
            "triangulations": len(tris[n]),
            "labelled_delta3": len(labelled),
            "delta3_classes": classes,
            "wtd2_classes": wtd,
        }
    return result


def enumeration_vertex_addition(max_n=8):
    """Paper's second enumeration: connected planar graphs by adding one
    vertex at a time (planarity by DMP here, NetworkX there), one graph
    per isomorphism class. Returns {n: [representatives]}."""
    classes = {1: [(0,)]}
    for n in range(2, max_n + 1):
        cand = []
        for adj in classes[n - 1]:
            for mask in range(1, 1 << (n - 1)):
                new = list(adj) + [mask]
                for i in range(n - 1):
                    if mask >> i & 1:
                        new[i] = adj[i] | (1 << (n - 1))
                cand.append(tuple(new))
        # planarity is isomorphism-invariant: dedup first, test reps only
        classes[n] = [g for g in dedup_classes(cand) if is_planar(g)]
    return classes


# ------------------------------------------------------- heuristics


def greedy_total_domination(adj, rng=None):
    """Greedy set cover on open neighbourhoods; returns mask or None."""
    n = len(adj)
    if any(a == 0 for a in adj):
        return None
    full = (1 << n) - 1
    covered = 0
    chosen = 0
    order = list(range(n))
    if rng is not None:
        rng.shuffle(order)
    while covered != full:
        best_v, best_gain = None, -1
        for v in order:
            if chosen >> v & 1:
                continue
            gain = bin(adj[v] & ~covered).count("1")
            if gain > best_gain:
                best_v, best_gain = v, gain
        chosen |= 1 << best_v
        covered |= adj[best_v]
    # prune to minimal
    for v in range(n):
        if chosen >> v & 1 and is_total_dominating(adj, chosen ^ (1 << v)):
            chosen ^= 1 << v
    return chosen


def random_planar_delta3(n, rng, tris=None):
    """Random spanning subgraph of a random triangulation class, conditioned
    on delta>=3 (rejection on edge deletions)."""
    if tris is None:
        tris = triangulation_classes(n)
    faces = rng.choice(tris[n])
    g = faces_to_graph(faces, n)
    es = edges_of(g)
    for _ in range(200):
        keep = [e for e in es if rng.random() < 0.75]
        sub = adj_from_edges(n, keep)
        if min(degrees(sub)) >= 3 and is_connected(sub):
            return sub
    return g


def stacked_triangulation(n, rng):
    """Random maximal planar graph by repeatedly stacking a vertex into a
    random face (works for any n >= 4)."""
    faces = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
    for v in range(4, n):
        f = rng.choice(faces)
        faces.remove(f)
        for a, b in itertools.combinations(sorted(f), 2):
            faces.append(tuple(sorted((a, b, v))))
    return faces_to_graph(faces, n)


def gamma_t_exact(adj):
    """Total domination number by branch-and-bound on an uncovered vertex
    (choose which neighbour covers it); exact for much larger n than the
    subset enumeration in gamma_t."""
    n = len(adj)
    if any(a == 0 for a in adj):
        return None
    full = (1 << n) - 1
    best = [bin(greedy_total_domination(adj)).count("1")]
    max_cover = max(bin(a).count("1") for a in adj)

    def bt(chosen_mask, covered, size):
        if covered == full:
            best[0] = min(best[0], size)
            return
        uncovered = full & ~covered
        lower = -(-bin(uncovered).count("1") // max_cover)
        if size + lower >= best[0]:
            return
        v = (uncovered & -uncovered).bit_length() - 1
        cands = neighbours(adj, v)
        cands.sort(key=lambda u: -bin(adj[u] & uncovered).count("1"))
        for u in cands:
            bt(chosen_mask | (1 << u), covered | adj[u], size + 1)

    bt(0, 0, 0)
    return best[0]


def find_bad_tds(adj):
    """A total dominating set containing no dominating pair, or None.
    Existence is equivalent to NOT being in WTD(2) (when a dominating
    pair exists): a minimal subset of a bad TDS is a minimal TDS whose
    size is not 2. Backtracking on uncovered vertices, never adding a
    vertex that would complete a dominating pair."""
    n = len(adj)
    pairs = dominating_edges(adj)
    if not pairs:
        return None
    partner = [0] * n
    for i, j in pairs:
        partner[i] |= 1 << j
        partner[j] |= 1 << i
    full = (1 << n) - 1
    seen = set()

    def bt(chosen, covered):
        if covered == full:
            return chosen
        if (chosen, covered) in seen:
            return None
        seen.add((chosen, covered))
        uncovered = full & ~covered
        v = (uncovered & -uncovered).bit_length() - 1
        for u in neighbours(adj, v):
            if chosen >> u & 1:
                continue
            if partner[u] & chosen:
                continue
            r = bt(chosen | (1 << u), covered | adj[u])
            if r is not None:
                return r
        return None

    return bt(0, 0)


def is_wtd2_fast(adj):
    if any(a == 0 for a in adj):
        return False
    if not dominating_edges(adj):
        return False
    return find_bad_tds(adj) is None
