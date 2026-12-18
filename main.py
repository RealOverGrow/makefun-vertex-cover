# Authored by Denireng (make.fun entry).
"""Exact minimum vertex cover, least CPU.

Reads /input/<id>.in -> writes /output/<id>.out (one integer per graph).
With no /input/*.in files, reads stdin and writes stdout (public sample).
Stdlib only.

Method per connected component:
  * bipartite components -> Koenig: cover size = maximum matching size
  * sparse components    -> branch-and-reduce (leaf rule, isolated strip,
    maximal-matching lower bound, branch on max-degree vertex:
    take it, or take all its neighbours), memoised on the vertex mask
  * dense components     -> maximum clique on the complement graph
    (Tomita MCQ colouring bound over bitmasks); cover = n - clique
"""
import os
import sys

sys.setrecursionlimit(10000)


def _bipartite_cover(adj, verts):
    """Return max-matching size if the component is bipartite, else -1."""
    color = {}
    left = []
    for s in verts:
        if s in color:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            if color[v] == 0:
                left.append(v)
            nb = adj[v]
            cv = color[v] ^ 1
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                c = color.get(u)
                if c is None:
                    color[u] = cv
                    stack.append(u)
                elif c != cv:
                    return -1
    match_r = {}  # right vertex -> left vertex

    def try_k(u, seen):
        nb = adj[u]
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if v in seen:
                continue
            seen.add(v)
            w = match_r.get(v)
            if w is None or try_k(w, seen):
                match_r[v] = u
                return True
        return False

    size = 0
    # Fewest neighbours first: fewer augmenting-path retries.
    left.sort(key=lambda v: adj[v].bit_count())
    for u in left:
        if try_k(u, set()):
            size += 1
    return size


def _sparse_cover(adj, mask):
    """Branch-and-reduce exact cover size for a sparse component mask."""
    # Greedy upper bound: repeatedly take a max-degree vertex.
    m = mask
    ub = 0
    while m:
        bv, bd = -1, 0
        mm = m
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & m).bit_count()
            if d > bd:
                bv, bd = v, d
        if bd == 0:
            break
        ub += 1
        m &= ~(1 << bv)
    best = [ub]
    memo = {}

    def rec(mask, chosen):
        # Reductions: strip isolated vertices, apply the leaf rule
        # (a leaf's neighbour is in some minimum cover).
        while True:
            leaf_nb = -1
            mm = mask
            stripped = mask
            while mm:
                b = mm & -mm
                v = b.bit_length() - 1
                mm ^= b
                d = adj[v] & mask
                if not d:
                    stripped &= ~b
                elif d & (d - 1) == 0:
                    leaf_nb = d.bit_length() - 1
            if stripped != mask:
                mask = stripped
                if not mask:
                    break
                continue
            if leaf_nb >= 0:
                chosen += 1
                mask &= ~(1 << leaf_nb)
                if not mask:
                    break
                continue
            break
        if not mask:
            if chosen < best[0]:
                best[0] = chosen
            return
        if chosen >= best[0]:
            return
        seen = memo.get(mask)
        if seen is not None and seen <= chosen:
            return
        memo[mask] = chosen
        # Maximal-matching lower bound + max-degree vertex in one scan.
        matched = 0
        lb = 0
        bv, bd, bnb = -1, -1, 0
        mm = mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            nb = adj[v] & mask
            d = nb.bit_count()
            if d > bd:
                bv, bd, bnb = v, d, nb
            if not matched & b:
                free = nb & ~matched
                if free:
                    lb += 1
                    matched |= b | (free & -free)
        if chosen + lb >= best[0]:
            return
        # Branch: take v, or take every neighbour of v.
        rec(mask & ~(1 << bv), chosen + 1)
        if chosen + bd < best[0]:
            rec(mask & ~bnb & ~(1 << bv), chosen + bd)

    rec(mask, 0)
    return best[0]


def _dense_cover(adj, verts, comp):
    """Cover = n - max clique of the complement (Tomita MCQ, bitmasks).

    Vertices keep their original labels; cadj[v] is v's non-neighbour mask
    inside the component, built with two bit operations per vertex.
    """
    k = len(verts)
    cadj = [0] * 40
    for v in verts:
        cadj[v] = comp & ~adj[v] & ~(1 << v)
    # Greedy clique lower bound, highest complement degree first.
    cand = comp
    greedy = 0
    for _, v in sorted((-cadj[v].bit_count(), v) for v in verts):
        if cand >> v & 1:
            greedy += 1
            cand &= cadj[v]
    best = [greedy]

    def expand(size, p):
        # Greedy colouring of p: verts[] with non-decreasing colour bounds.
        verts_c = []
        colors = []
        uncolored = p
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                avail ^= b
                uncolored ^= b
                verts_c.append(v)
                colors.append(color)
                avail &= ~cadj[v]
        for idx in range(len(verts_c) - 1, -1, -1):
            if size + colors[idx] <= best[0]:
                return
            v = verts_c[idx]
            new_p = p & cadj[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best[0]:
                best[0] = size + 1
            p &= ~(1 << v)

    expand(0, comp)
    return k - best[0]


def solve_graph(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    total = 0
    rest = active
    while rest:
        # Flood one connected component.
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                f ^= b
                nxt |= adj[b.bit_length() - 1]
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        verts = []
        mm = comp
        edges2 = 0
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            verts.append(v)
            edges2 += (adj[v] & comp).bit_count()
        k = len(verts)
        if k == 2:
            total += 1
            continue
        bip = _bipartite_cover(adj, verts)
        if bip >= 0:
            total += bip
        elif edges2 <= 3 * k:  # average degree <= 3: sparse branch-reduce
            total += _sparse_cover(adj, comp)
        else:
            total += _dense_cover(adj, verts, comp)
    return total


def solve_data(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    assert 1 <= t <= 64, "gate: T in 1..64"
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        assert 1 <= n <= 40, "gate: N in 1..40"
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_graph(n, adj)))
    assert len(out) == t, "gate: one output line per graph"
    return "\n".join(out) + "\n"


def main():
    in_dir = os.environ.get("INPUT_DIR", "/input")
    out_dir = os.environ.get("OUTPUT_DIR", "/output")
    names = []
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in sorted(names):
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve_data(fh.read())
            out_path = os.path.join(out_dir, name[:-3] + ".out")
            with open(out_path, "w") as fh:
                fh.write(result)
            assert os.path.exists(out_path), "gate: /output/<id>.out written"
    else:
        data = sys.stdin.buffer.read()
        if data.split():
            sys.stdout.write(solve_data(data))


if __name__ == "__main__":
    main()
