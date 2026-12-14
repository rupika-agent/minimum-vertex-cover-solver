#!/usr/bin/env python3
"""Exact minimum vertex cover solver (make.fun program/v1).

Reads a batch of undirected graphs from /input/<id>.in (the only file in
/input) and writes the exact minimum vertex cover size of each graph, one
integer per line, to /output/<id>.out.  When run outside the grader (no
/input directory) it reads stdin and writes stdout, so the listing's sample
check works too.

Method (pure Python 3.13 standard library, deterministic, no randomness,
no clock, no network):
  * kernelization: delete isolated vertices, degree-1 rule (take the
    neighbour), degree-2 rule (neighbours adjacent -> take both; otherwise
    fold the three vertices into one), repeated to a fixed point;
  * sparse graphs: branch and bound on the kernel with a maximal-matching
    lower bound, memoised on the remaining vertex mask, branching on a
    maximum-degree vertex (include it, or exclude it and take all its
    neighbours);
  * dense graphs: minimum vertex cover = n - alpha(G), and alpha(G) is the
    max clique of the complement, found with a Tomita-style bitset
    branch-and-bound (greedy colouring bound).  The complement of a dense
    graph is sparse, so this is fast exactly where branch-and-bound is not.

Input format: line 1 T (1..64); each graph: 'N M' then M lines 'u v'.
N <= 40.  Output: one integer per line.
"""

import os
import sys

sys.setrecursionlimit(100000)


# --------------------------------------------------------------------------
# greedy bounds
# --------------------------------------------------------------------------

def greedy_cover(n, adj):
    """Greedy vertex cover size: repeatedly take a max-degree vertex."""
    alive = (1 << n) - 1
    cover = 0
    while alive:
        best_v = -1
        best_d = 0
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & alive).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        cover += 1
        alive &= ~(1 << best_v)
    return cover


def greedy_is_size(n, adj):
    """Greedy independent set size: repeatedly take a min-degree vertex."""
    alive = (1 << n) - 1
    size = 0
    while alive:
        best_v = -1
        best_d = 1 << 30
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & alive).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
        size += 1
        alive &= ~((1 << best_v) | adj[best_v])
    return size


# --------------------------------------------------------------------------
# kernelization (dict-based, supports folding with fresh vertex ids)
# --------------------------------------------------------------------------

def kernelize(n, adj):
    """Reduce the graph. Returns (forced_cost, verts, adj_compact).

    verts: list of surviving vertex ids; adj_compact: list of bitmasks over
    positions 0..len(verts)-1.
    """
    nbr = {}
    for v in range(n):
        if adj[v]:
            nbr[v] = adj[v]
    cost = 0
    nxt = n

    def remove(v):
        nbr.pop(v, None)
        bit = ~(1 << v)
        for w in nbr:
            nbr[w] &= bit

    while True:
        # drop isolated vertices
        iso = [v for v, m in nbr.items() if m == 0]
        if iso:
            for v in iso:
                nbr.pop(v, None)
            continue
        if not nbr:
            break
        progress = False
        for v, m in list(nbr.items()):
            d = m.bit_count()
            if d == 1:
                u = (m & -m).bit_length() - 1
                cost += 1
                remove(u)
                remove(v)
                progress = True
                break
            if d == 2:
                m2 = m
                a = (m2 & -m2).bit_length() - 1
                m2 &= ~(1 << a)
                b = (m2 & -m2).bit_length() - 1
                if (nbr[a] >> b) & 1:
                    # neighbours adjacent: an optimum cover holds both
                    cost += 2
                    remove(a)
                    remove(b)
                    remove(v)
                else:
                    # fold v, a, b into one fresh vertex
                    cost += 1
                    new_mask = (nbr[a] | nbr[b]) & ~((1 << v) | (1 << a) | (1 << b))
                    remove(v)
                    remove(a)
                    remove(b)
                    z = nxt
                    nxt += 1
                    nbr[z] = new_mask
                    for w in list(nbr):
                        if (new_mask >> w) & 1:
                            nbr[w] |= 1 << z
                progress = True
                break
        if not progress:
            break

    verts = sorted(nbr)
    pos = {v: i for i, v in enumerate(verts)}
    adj_c = []
    for v in verts:
        m = nbr[v]
        cm = 0
        while m:
            lsb = m & -m
            u = lsb.bit_length() - 1
            m ^= lsb
            j = pos.get(u)
            if j is not None:
                cm |= 1 << j
        adj_c.append(cm)
    return cost, verts, adj_c


# --------------------------------------------------------------------------
# branch and bound for sparse graphs
# --------------------------------------------------------------------------

class _TooBig(Exception):
    pass


def vc_branch_and_bound(k, adj, upper, budget):
    """Exact MVC size of a k-vertex graph given by bitmask adjacency.

    upper: a valid upper bound (exclusive pruning threshold).  budget: max
    recursive calls; raises _TooBig when exceeded.
    """
    best = [upper]
    memo = {}
    calls = [0]
    full = (1 << k) - 1

    def rec(mask, c):
        calls[0] += 1
        if calls[0] > budget:
            raise _TooBig
        if c >= best[0]:
            return
        if mask == 0:
            best[0] = c
            return
        # One pass over the remaining vertices: a greedy maximal matching
        # (a valid lower bound: each matched edge needs its own cover
        # vertex) and the maximum-degree vertex to branch on.
        lb = 0
        unmatched = mask
        bv = -1
        bd = -1
        m = mask
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d > bd:
                bd = d
                bv = v
            if (unmatched >> v) & 1:
                nb = adj[v] & unmatched
                nb &= ~(1 << v)
                if nb:
                    lb += 1
                    w = (nb & -nb).bit_length() - 1
                    unmatched &= ~((1 << v) | (1 << w))
        if lb == 0:
            best[0] = c
            return
        if c + lb >= best[0]:
            return
        prev = memo.get(mask)
        if prev is not None and prev <= c:
            return
        memo[mask] = c
        nmask = adj[bv] & mask
        # include bv
        rec(mask & ~(1 << bv), c + 1)
        # exclude bv: take all its neighbours
        rec(mask & ~((1 << bv) | nmask), c + bd)

    rec(full, 0)
    return best[0]


# --------------------------------------------------------------------------
# max clique (Tomita MCQ) on the complement, for dense graphs
# --------------------------------------------------------------------------

def max_clique_size(k, adj):
    """Size of a maximum clique; adj is a list of bitmasks over 0..k-1."""
    best = [0]

    def greedy_clique():
        # seed the incumbent with a greedy clique (max-degree first)
        alive = (1 << k) - 1
        size = 0
        while alive:
            bv = -1
            bd = -1
            m = alive
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & alive).bit_count()
                if d > bd:
                    bd = d
                    bv = v
            size += 1
            alive &= adj[bv]
            alive &= ~(1 << bv)
        return size

    best[0] = greedy_clique()

    def color_sort(verts):
        # greedy colouring; returns list of (vertex, colour) sorted by
        # colour ascending (colour = 1-based upper bound on clique size)
        classes = []
        out = []
        for v in verts:
            c = 0
            while c < len(classes) and (classes[c] & adj[v]):
                c += 1
            if c == len(classes):
                classes.append(0)
            classes[c] |= 1 << v
            out.append((v, c + 1))
        # vertices must be ordered by non-decreasing colour: when expand()
        # processes vertex i, every candidate before it has colour <= its
        # own, which is what makes depth + colour a valid upper bound.
        out.sort(key=lambda vc: vc[1])
        return out

    def expand(r, depth):
        i = len(r) - 1
        while i >= 0:
            v, col = r[i]
            if depth + col <= best[0]:
                return
            cand = [u for (u, _c) in r[:i] if (adj[v] >> u) & 1]
            if cand:
                expand(color_sort(cand), depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            i -= 1

    order = sorted(range(k), key=lambda v: adj[v].bit_count(), reverse=True)
    expand(color_sort(order), 0)
    return best[0]


# --------------------------------------------------------------------------
# per-graph driver
# --------------------------------------------------------------------------

def solve_component(n, adj):
    """Exact MVC size of one connected component."""
    if n == 0:
        return 0
    m_edges = sum(a.bit_count() for a in adj) // 2
    if m_edges == 0:
        return 0
    # upper bound on the original graph
    ub = greedy_cover(n, adj)
    alt = n - greedy_is_size(n, adj)
    if alt < ub:
        ub = alt
    # complete graph shortcut
    if m_edges == n * (n - 1) // 2:
        return n - 1

    cost, verts, adj_c = kernelize(n, adj)
    k = len(verts)
    if k == 0:
        return cost
    # MVC(G) = cost + MVC(kernel) and MVC(G) <= ub, so ub - cost bounds
    # the kernel subproblem; no second greedy pass is needed.
    kernel_ub = ub - cost

    density = (2 * m_edges) / (n * (n - 1)) if n > 1 else 0.0
    if density >= 0.5:
        # dense: MVC = n - alpha(G); alpha(G) = omega(complement)
        comp = []
        full = (1 << n) - 1
        for v in range(n):
            comp.append((full & ~(1 << v) & ~adj[v]))
        alpha = max_clique_size(n, comp)
        ans = n - alpha
        return ans if ans < ub else ub

    try:
        sub = vc_branch_and_bound(k, adj_c, kernel_ub, budget=400000)
    except _TooBig:
        # fall back to the complement max-clique route (exact as well)
        comp = []
        full = (1 << n) - 1
        for v in range(n):
            comp.append((full & ~(1 << v) & ~adj[v]))
        return n - max_clique_size(n, comp)
    return cost + sub


def solve_one(n, adj):
    """Exact MVC size; components are independent, so solve each alone."""
    if n == 0:
        return 0
    total = 0
    seen = 0
    full = (1 << n) - 1
    while seen != full:
        rest = full & ~seen
        seed = (rest & -rest).bit_length() - 1
        # BFS over this component
        comp_mask = 0
        frontier = 1 << seed
        while frontier:
            comp_mask |= frontier
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                v = lsb.bit_length() - 1
                f ^= lsb
                nxt |= adj[v]
            frontier = nxt & rest & ~comp_mask
        seen |= comp_mask
        verts = []
        m = comp_mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        pos = {v: i for i, v in enumerate(verts)}
        sub = []
        for v in verts:
            mask = adj[v] & comp_mask
            cm = 0
            while mask:
                lsb = mask & -mask
                u = lsb.bit_length() - 1
                mask ^= lsb
                cm |= 1 << pos[u]
            sub.append(cm)
        total += solve_component(len(verts), sub)
    return total


# --------------------------------------------------------------------------
# I/O
# --------------------------------------------------------------------------

def solve_all(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if 0 <= u < n and 0 <= v < n and u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(solve_one(n, adj)))
    return out


def main():
    in_path = None
    out_path = None
    try:
        names = sorted(os.listdir("/input"))
        ins = [x for x in names if x.endswith(".in")]
        if ins:
            in_path = os.path.join("/input", ins[0])
            out_path = os.path.join(
                "/output", ins[0][:-3] + ".out")
    except OSError:
        in_path = None
    if in_path is not None:
        with open(in_path, "rb") as f:
            data = f.read()
        os.makedirs("/output", exist_ok=True)
        result = "\n".join(solve_all(data))
        with open(out_path, "w") as f:
            f.write(result + "\n" if result else "")
    else:
        data = sys.stdin.buffer.read()
        result = "\n".join(solve_all(data))
        sys.stdout.write(result + "\n" if result else "")


if __name__ == "__main__":
    main()
