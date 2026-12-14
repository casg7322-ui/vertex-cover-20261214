"""Exact minimum vertex cover size for a batch of graphs (N <= 40).

Minimum vertex cover = N - (maximum independent set), and a maximum
independent set of G is a maximum clique of the complement graph.
The clique search is Tomita's MCS branch and bound: candidates are
greedily coloured (bitmask colour classes), and a branch is pruned
when depth + colour can no longer beat the best clique found.
A few cheap greedy independent-set passes seed the lower bound.
Standard library only; reads /input/<id>.in, writes /output/<id>.out
(MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR override the directories).
"""
import os

BIT = [1 << i for i in range(40)]


def alpha(n, adj):
    """Size of a maximum independent set: sum over connected components."""
    total = 0
    rest = (1 << n) - 1
    while rest:
        # One connected component by bitmask frontier expansion.
        comp = rest & -rest
        frontier = comp
        while frontier:
            nxt = 0
            m = frontier
            while m:
                l = m & -m
                nxt |= adj[l.bit_length() - 1]
                m ^= l
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        total += alpha_comp(comp, adj)
    return total


def bipartite_alpha(mask, adj):
    """MIS size if the induced subgraph is bipartite, else None.

    Koenig's theorem: alpha = |V| - (maximum matching size).
    Two-colouring is done with bitmask BFS layers; the matching is
    Kuhn's augmenting-path search from the smaller colour class.
    """
    colour = [0, 0]
    seen = 0
    rest = mask
    while rest:
        seed = rest & -rest
        colour[0] |= seed
        seen |= seed
        frontier = seed
        side = 0
        while frontier:
            nxt = 0
            m = frontier
            while m:
                l = m & -m
                nxt |= adj[l.bit_length() - 1]
                m ^= l
            nxt &= mask
            if nxt & colour[side]:
                return None
            nxt &= ~seen
            side ^= 1
            colour[side] |= nxt
            seen |= nxt
            frontier = nxt
        rest = mask & ~seen
    left, right = colour
    if left.bit_count() > right.bit_count():
        left, right = right, left
    match_r = {}

    def augment(u, visited):
        nb = adj[u] & mask
        while nb:
            l = nb & -nb
            w = l.bit_length() - 1
            nb ^= l
            if w in visited:
                continue
            visited.add(w)
            if w not in match_r or augment(match_r[w], visited):
                match_r[w] = u
                return True
        return False

    m = left
    while m:
        l = m & -m
        augment(l.bit_length() - 1, set())
        m ^= l
    return mask.bit_count() - len(match_r)


def alpha_comp(comp, adj):
    """MIS size of one component, after leaf/isolated reductions.

    A vertex of degree 0 or 1 is in some maximum independent set
    (for a leaf, take the leaf rather than its only neighbour), so
    take it and delete it together with its neighbours.
    """
    taken = 0
    mask = comp
    while mask:
        m = mask
        low = -1
        while m:
            l = m & -m
            v = l.bit_length() - 1
            m ^= l
            if (adj[v] & mask).bit_count() <= 1:
                low = v
                break
        if low < 0:
            break
        taken += 1
        mask &= ~(adj[low] | (1 << low))
    if not mask:
        return taken
    bip = bipartite_alpha(mask, adj)
    if bip is not None:
        return taken + bip
    verts = []
    m = mask
    while m:
        l = m & -m
        verts.append(l.bit_length() - 1)
        m ^= l
    n = len(verts)
    gdeg = [0] * len(adj)
    deg_sum = 0
    for v in verts:
        d = (adj[v] & mask).bit_count()
        gdeg[v] = d
        deg_sum += d
    # Greedy independent-set lower bounds in a few static orders.
    best = 0
    for order in (sorted(verts, key=gdeg.__getitem__), verts, verts[::-1]):
        rest = mask
        c = 0
        for v in order:
            if (rest >> v) & 1:
                c += 1
                rest &= ~(adj[v] | (1 << v))
                if not rest:
                    break
        if c > best:
            best = c
    if deg_sum > 16 * n:
        # Dense: degeneracy relabelling would cost O(m) for little
        # gain; build complement adjacency directly (it is sparse).
        order = verts
        pos = {v: i for i, v in enumerate(order)}
        cadj = [0] * n
        for i, v in enumerate(order):
            nb = mask ^ adj[v] ^ (1 << v)
            r = 0
            while nb:
                l = nb & -nb
                r |= 1 << pos[l.bit_length() - 1]
                nb ^= l
            cadj[i] = r
        return taken + alpha_mcs(n, cadj, best)
    # Relabel by reverse degeneracy order of the complement (core
    # vertices first): repeatedly remove a vertex of maximum degree
    # in G (= minimum degree in the complement), then reverse.
    rem = verts[:]
    removal = []
    while rem:
        v = max(rem, key=gdeg.__getitem__)
        rem.remove(v)
        removal.append(v)
        nb = adj[v] & mask
        while nb:
            l = nb & -nb
            gdeg[l.bit_length() - 1] -= 1
            nb ^= l
    order = removal[::-1]
    pos = {v: i for i, v in enumerate(order)}
    full = (1 << n) - 1
    cadj = [0] * n
    for i, v in enumerate(order):
        nb = adj[v] & mask
        r = 0
        while nb:
            l = nb & -nb
            r |= 1 << pos[l.bit_length() - 1]
            nb ^= l
        cadj[i] = full ^ r ^ (1 << i)
    return taken + alpha_mcs(n, cadj, best)


def alpha_mcs(n, cadj, best):
    """Maximum clique size of the complement graph, given a lower bound."""
    full = (1 << n) - 1

    def expand(P, depth):
        nonlocal best
        verts = []
        colors = []
        color = 0
        p = P
        while p:
            color += 1
            avail = p
            while avail:
                l = avail & -avail
                v = l.bit_length() - 1
                verts.append(v)
                colors.append(color)
                p ^= l
                avail &= p & ~cadj[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            newP = P & cadj[v]
            if newP:
                expand(newP, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P ^= 1 << v

    expand(full, 0)
    return best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))
    out = []
    i = 1
    for _ in range(data[0]):
        n, m = data[i], data[i + 1]
        i += 2
        adj = [0] * n
        bit = BIT
        for _ in range(m):
            u, v = data[i], data[i + 1]
            i += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(n - alpha(n, adj)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
