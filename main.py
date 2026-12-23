# Maximum independent set size, exact, fast.
# Reads one batch of graphs from the single file in the input directory
# (MAKEFUN_INPUT_DIR, else /input) and writes one answer per line to the
# matching file in the output directory (MAKEFUN_OUTPUT_DIR, else /output).
# Falls back to stdin/stdout when no input directory exists (local testing).
# Python 3.13, standard library only. Deterministic: no randomness, no
# dict/set iteration order dependence, same bytes on every run.

import os
import sys


# ---------------------------------------------------------------- I/O

def _read_input():
    # Returns (data_bytes, out_path_or_None).
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = sorted(os.listdir(in_dir))
    except OSError:
        names = []
    names = [n for n in names if n.endswith(".in")]
    if not names:
        # Local fallback: stdin in, stdout out.
        return sys.stdin.buffer.read(), None
    in_path = os.path.join(in_dir, names[0])
    with open(in_path, "rb") as f:
        data = f.read()
    stem = names[0][:-3]
    out_path = os.path.join(out_dir, stem + ".out")
    return data, out_path


# ------------------------------------------------------- graph solving

def _components(adj, n):
    # Connected components as bitmasks, via bitset BFS.
    full = (1 << n) - 1
    seen = 0
    comps = []
    while seen != full:
        rest = full & ~seen
        seed = rest & -rest
        comp = 0
        frontier = seed
        while frontier:
            comp |= frontier
            nxt = 0
            m = frontier
            while m:
                lsb = m & -m
                nxt |= adj[lsb.bit_length() - 1]
                m ^= lsb
            frontier = nxt & ~comp
        comps.append(comp)
        seen |= comp
    return comps


def _bipartite_alpha(adj, comp):
    # If the component is bipartite, alpha = n - max matching (Konig).
    # Returns the size, or -1 when not bipartite.
    # BFS 2-colouring; left = colour 0, right = colour 1.
    verts = []
    m = comp
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    k = len(verts)
    pos = {}
    for i, v in enumerate(verts):
        pos[v] = i
    colour = [-1] * k
    left = []
    right = []
    # BFS over the component (it is connected).
    colour[0] = 0
    stack = [0]
    while stack:
        i = stack.pop()
        v = verts[i]
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            j = pos[lsb.bit_length() - 1]
            nb ^= lsb
            if colour[j] < 0:
                colour[j] = colour[i] ^ 1
                stack.append(j)
            elif colour[j] == colour[i]:
                return -1
    for i in range(k):
        if colour[i] == 0:
            left.append(i)
        else:
            right.append(i)
    # Kuhn augmenting-path matching, left -> right.
    adj_l = []
    for i in left:
        v = verts[i]
        lst = []
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            j = pos[lsb.bit_length() - 1]
            nb ^= lsb
            if colour[j] == 1:
                lst.append(j)
        adj_l.append(lst)
    # Map right index (position in verts) to 0..len(right)-1 for match array.
    rpos = {}
    for t, j in enumerate(right):
        rpos[j] = t
    adj_l = [[rpos[j] for j in lst] for lst in adj_l]
    match_r = [-1] * len(right)

    def augment(u, seen):
        for w in adj_l[u]:
            if seen[w]:
                continue
            seen[w] = True
            if match_r[w] < 0 or augment(match_r[w], seen):
                match_r[w] = u
                return True
        return False

    matching = 0
    for u in range(len(left)):
        if augment(u, [False] * len(right)):
            matching += 1
    return k - matching


def _max_clique_complement(adj, comp, n):
    # alpha of the component = omega of its complement.
    # Tomita-style branch and bound on the complement graph with a greedy
    # colouring bound (colour classes are independent sets in the
    # complement, i.e. cliques in the original graph). Colour classes are
    # kept as bitmasks (no per-vertex order/color lists are built).
    # adj: global adjacency bitmasks; comp: component bitmask.
    adjbar = [0] * n
    m = comp
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        adjbar[v] = comp & ~(adj[v] | (1 << v))
        m ^= lsb
    # Greedy lower bound: greedy independent set in the original graph.
    rem = comp
    best = 0
    while rem:
        # vertex of minimum degree inside rem
        bv = -1
        bd = 1 << 30
        mm = rem
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            d = (adj[v] & rem).bit_count()
            if d < bd:
                bd = d
                bv = v
            mm ^= lsb
        best += 1
        rem &= ~(adj[bv] | (1 << bv))
    # Branch and bound (recursive; depth <= alpha <= 48).
    def expand(cands, depth):
        nonlocal best
        # Greedy colouring of the complement restricted to cands:
        # vertices in decreasing complement-degree order, each to the
        # first colour class holding no complement-neighbour of it.
        # Each class is an independent set in the complement.
        vs = []
        mm = cands
        while mm:
            lsb = mm & -mm
            vs.append(lsb.bit_length() - 1)
            mm ^= lsb
        vs = sorted(vs, key=lambda v: -(adjbar[v] & cands).bit_count())
        classes = []
        for v in vs:
            nb = adjbar[v]
            bit = 1 << v
            for ci in range(len(classes)):
                if classes[ci] & nb == 0:
                    classes[ci] |= bit
                    break
            else:
                classes.append(bit)
        c = cands
        for ci in range(len(classes) - 1, -1, -1):
            if ci + 1 + depth <= best:
                return
            m = classes[ci] & c
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                new_cands = c & adjbar[v]
                if new_cands:
                    expand(new_cands, depth + 1)
                c &= ~lsb
                if depth + 1 > best:
                    best = depth + 1

    expand(comp, 0)
    return best


def _solve_graph(adj, n):
    if n == 0:
        return 0
    total = 0
    for comp in _components(adj, n):
        k = comp.bit_count()
        if k == 1:
            total += 1
            continue
        # Edge count inside the component.
        e = 0
        m = comp
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            e += (adj[v] & comp).bit_count()
            m ^= lsb
        e //= 2
        if e == 0:
            total += k
            continue
        if e == k * (k - 1) // 2:
            total += 1
            continue
        r = _bipartite_alpha(adj, comp)
        if r >= 0:
            total += r
            continue
        total += _max_clique_complement(adj, comp, n)
    return total


def main():
    data, out_path = _read_input()
    nums = list(map(int, data.split()))
    if not nums:
        if out_path is not None:
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with open(out_path, "wb") as f:
                f.write(b"")
        return
    it = iter(nums)
    t = next(it)
    out_lines = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out_lines.append(str(_solve_graph(adj, n)))
    out = ("\n".join(out_lines) + "\n").encode()
    if out_path is not None:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        with open(out_path, "wb") as f:
            f.write(out)
    else:
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    main()
