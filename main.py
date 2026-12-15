import os


def color_sort(cadj, cand):
    # Greedy coloring of the complement graph over candidate mask `cand`.
    # Returns (order, colors): vertices grouped by color class, colors
    # non-decreasing. A color class is a clique of the original graph,
    # so colors[i] bounds any independent set inside order[:i + 1].
    order = []
    colors = []
    order_append = order.append
    colors_append = colors.append
    uncolored = cand
    color = 0
    while uncolored:
        color += 1
        avail = uncolored
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            order_append(v)
            colors_append(color)
            uncolored ^= lsb
            avail &= ~cadj[v]
            avail ^= lsb
    return order, colors


def color_sort_smart(adj, cadj, cand):
    # Like color_sort, but each clique of the original graph (color
    # class of the complement) is grown by repeatedly taking the
    # candidate with most neighbours still available, which tends to
    # make larger cliques and a tighter bound. Costs a scan per pick,
    # so it is used only for the root coloring of sparse components.
    order = []
    colors = []
    uncolored = cand
    color = 0
    while uncolored:
        color += 1
        avail = uncolored
        while avail:
            m = avail
            bv = -1
            bd = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & avail).bit_count()
                if d > bd:
                    bd = d
                    bv = v
            bit = 1 << bv
            order.append(bv)
            colors.append(color)
            uncolored ^= bit
            avail &= ~cadj[bv]
            avail ^= bit
    return order, colors


def greedy_independent(adj, cand):
    # Dynamic minimum-degree greedy independent set inside `cand`:
    # a strong incumbent for the branch and bound below.
    count = 0
    while cand:
        m = cand
        bv = -1
        bd = 99
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & cand).bit_count()
            if d < bd:
                bd = d
                bv = v
                if d == 0:
                    break
        count += 1
        cand &= ~((1 << bv) | adj[bv])
    return count


def bbmc_core(adj, comp):
    # Maximum independent set size of the component `comp`, found as a
    # maximum clique of the complement graph by branch and bound with
    # a greedy-coloring bound (Tomita-style, bitmask candidates).
    cadj = [0] * 40
    m = comp
    degree_sum = 0
    while m:
        lsb = m & -m
        v = lsb.bit_length() - 1
        cadj[v] = comp ^ lsb ^ adj[v]
        degree_sum += (adj[v] & comp).bit_count()
        m ^= lsb
    n_comp = comp.bit_count()
    if n_comp >= 28 and degree_sum <= 7 * n_comp:
        order, colors = color_sort_smart(adj, cadj, comp)
    else:
        order, colors = color_sort(cadj, comp)
    # Greedy clique of the complement (independent set of the original)
    # walking the coloring from the largest color down: a first incumbent.
    best = 0
    cand = comp
    for i in range(len(order) - 1, -1, -1):
        v = order[i]
        if cand >> v & 1:
            best += 1
            cand &= cadj[v]
            if not cand:
                break
    if best >= colors[-1]:
        return best
    greedy = greedy_independent(adj, comp)
    if greedy > best:
        best = greedy
    if best >= colors[-1]:
        return best
    state = [best]

    def expand(depth, cand_mask, order, colors, cadj=cadj, state=state,
               color_sort=color_sort):
        # Branch on vertices from the largest color down; taking v keeps
        # only its complement-neighbours among those not yet branched on.
        for i in range(len(order) - 1, -1, -1):
            if depth + colors[i] <= state[0]:
                return
            v = order[i]
            bit = 1 << v
            rest = cand_mask ^ bit
            new_cand = rest & cadj[v]
            if new_cand:
                if depth + 1 + new_cand.bit_count() <= state[0]:
                    cand_mask = rest
                    continue
                sub_order, sub_colors = color_sort(cadj, new_cand)
                if depth + 1 + sub_colors[-1] > state[0]:
                    expand(depth + 1, new_cand, sub_order, sub_colors)
            elif depth + 1 > state[0]:
                state[0] = depth + 1
            cand_mask = rest

    expand(0, comp, order, colors)
    return state[0]


def max_independent(adj, comp):
    # Kernel reductions first: a vertex of degree at most 1, or of
    # degree 2 whose neighbours are adjacent, belongs to some maximum
    # independent set, so take it and delete it with its neighbours.
    # What remains (the hard core) is split again and solved exactly.
    add = 0
    cand = comp
    while cand:
        m = cand
        reduced = False
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & cand
            d = nb.bit_count()
            if d <= 1:
                add += 1
                cand &= ~(lsb | nb)
                reduced = True
                break
            if d == 2:
                a_bit = nb & -nb
                a = a_bit.bit_length() - 1
                b = (nb ^ a_bit).bit_length() - 1
                if adj[a] >> b & 1:
                    add += 1
                    cand &= ~(lsb | nb)
                    reduced = True
                    break
        if not reduced:
            break
    if not cand:
        return add
    if cand == comp:
        return bbmc_core(adj, cand)
    remaining = cand
    total = add
    while remaining:
        seed = remaining & -remaining
        sub = 0
        frontier = seed
        while frontier:
            sub |= frontier
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = neigh & cand & ~sub
        remaining &= ~sub
        # A reduced piece may have become bipartite-free small core;
        # bbmc_core is exact regardless of bipartiteness.
        total += bbmc_core(adj, sub)
    return total


def matching_size(adj, left, right):
    # Maximum bipartite matching by Kuhn augmenting paths. By Koenig's
    # theorem its size equals the minimum vertex cover of a bipartite
    # component, so forests and bipartite graphs never need branching.
    match_r = [-1] * 40
    left_vs = []
    m = left
    while m:
        lsb = m & -m
        left_vs.append(lsb.bit_length() - 1)
        m ^= lsb
    left_vs.sort(key=lambda v: (adj[v] & right).bit_count())

    def augment(u, seen):
        cand = adj[u] & right & ~seen[0]
        while cand:
            lsb = cand & -cand
            cand ^= lsb
            seen[0] |= lsb
            v = lsb.bit_length() - 1
            w = match_r[v]
            if w < 0 or augment(w, seen):
                match_r[v] = u
                return True
        return False

    total = 0
    for u in left_vs:
        if augment(u, [0]):
            total += 1
    return total


def cover_size(adj, n):
    # Split into connected components by bitmask BFS, two-coloring each
    # component on the way. Isolated vertices are in no component and
    # never belong to a minimum cover.
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    remaining = active
    answer = 0
    while remaining:
        seed = remaining & -remaining
        comp = 0
        side_a = seed
        side_b = 0
        frontier = seed
        bipartite = True
        parity = 0
        while frontier:
            comp |= frontier
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            if neigh & (side_a if parity == 0 else side_b):
                bipartite = False
            nxt = neigh & active & ~comp
            if parity == 0:
                side_b |= nxt
            else:
                side_a |= nxt
            frontier = nxt
            parity ^= 1
        remaining &= ~comp
        if bipartite:
            if side_a.bit_count() <= side_b.bit_count():
                answer += matching_size(adj, side_a, side_b)
            else:
                answer += matching_size(adj, side_b, side_a)
        else:
            answer += comp.bit_count() - max_independent(adj, comp)
    return answer


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[pos]
            v = nums[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out_lines.append(str(cover_size(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
