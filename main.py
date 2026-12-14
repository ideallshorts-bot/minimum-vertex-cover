import os

bc = int.bit_count
BIT = [1 << i for i in range(64)]


def component_mis(adj, rem):
    """Size of a maximum independent set of the induced subgraph on rem.

    Leaf peeling first (a leaf, or an isolated vertex, is always in some
    maximum independent set, and then its neighbour is in none), then a
    Tomita-style branch and bound: greedily partition the candidates into
    cliques, which colours the complement graph, so the colour of a vertex
    bounds any independent set drawn from the vertices up to it.

    The partition takes the lowest-numbered candidate first, so on sparse
    irregular components the vertices are first renumbered by increasing
    degree, and on sparse near-regular ones by decreasing triangle count;
    both orderings make the colour bound bite sooner.
    """
    cur = 0
    degsum = 0
    dmin = 100
    dmax = -1
    verts = []
    first = True
    while rem:
        leaves = []
        if first:
            degsum = 0
            dmin = 100
            dmax = -1
            verts = []
        m = rem
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = bc(adj[v] & rem)
            if first:
                degsum += d
                verts.append(v)
                if d < dmin:
                    dmin = d
                if d > dmax:
                    dmax = d
            if d <= 1:
                leaves.append(v)
            m ^= b
        first = False
        if not leaves:
            break
        for v in leaves:
            b = BIT[v]
            if rem & b:
                cur += 1
                rem &= ~((adj[v] & rem) | b)
    if not rem:
        return cur

    size = bc(rem)
    relabel = None
    if size >= 20 and cur == 0:
        if degsum <= 8 * size and dmax - dmin >= 4:
            relabel = "degree"
        elif 3.5 * size <= degsum <= 6.5 * size and dmax - dmin <= 1 \
                and size >= 36:
            relabel = "triangles"
    if relabel:
        if relabel == "degree":
            verts.sort(key=lambda v: bc(adj[v]))
        else:
            def triangles(v):
                t = 0
                mm = adj[v] & rem
                while mm:
                    b = mm & -mm
                    t += bc(adj[v] & adj[b.bit_length() - 1] & rem)
                    mm ^= b
                return t

            verts.sort(key=lambda v: -triangles(v))
        pos = [-1] * 64
        for i, v in enumerate(verts):
            pos[v] = i
        newadj = [0] * size
        for i, v in enumerate(verts):
            mm = adj[v] & rem
            nm = 0
            while mm:
                b = mm & -mm
                nm |= BIT[pos[b.bit_length() - 1]]
                mm ^= b
            newadj[i] = nm
        adj = newadj
        rem = (1 << size) - 1

    closed = [a | BIT[v] for v, a in enumerate(adj)]

    # Incumbent: repeatedly take a vertex of fewest remaining neighbours.
    r = rem
    best = 0
    while r:
        bv = -1
        bd = 100
        m = r
        while m:
            b = m & -m
            v = b.bit_length() - 1
            d = bc(adj[v] & r)
            if d < bd:
                bd = d
                bv = v
                if d <= 1:
                    break
            m ^= b
        best += 1
        r &= ~closed[bv]

    def expand(cur, cand):
        nonlocal best
        order = []
        colours = []
        r = cand
        colour = 0
        while r:
            colour += 1
            c = r
            while c:
                b = c & -c
                v = b.bit_length() - 1
                order.append(v)
                colours.append(colour)
                r ^= b
                c &= adj[v]
        for i in range(len(order) - 1, -1, -1):
            if cur + colours[i] <= best:
                return
            v = order[i]
            new_cand = cand & ~closed[v]
            if new_cand:
                expand(cur + 1, new_cand)
            elif cur + 1 > best:
                best = cur + 1
            cand ^= BIT[v]

    expand(0, rem)
    return cur + best


def min_cover(adj, n):
    rem = 0
    isolated = 0
    for v in range(n):
        if adj[v]:
            rem |= BIT[v]
        else:
            isolated += 1
    mis = isolated
    while rem:
        seed = rem & -rem
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                nxt |= adj[b.bit_length() - 1]
                m ^= b
            frontier = nxt & rem & ~comp
            comp |= frontier
        rem &= ~comp
        mis += component_mis(adj, comp)
    return n - mis


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = ""
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    if len(data) > 30000:
        # Every token is a count of at most 1560 or a vertex below 40, so a
        # table of their spellings converts a large batch faster than int().
        cache = {str(i).encode(): i for i in range(1561)}
        nums = list(map(cache.__getitem__, data.split()))
    else:
        nums = list(map(int, data.split()))
    pos = 1
    answers = []
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        end = pos + 2 * m
        for u, v in zip(nums[pos:end:2], nums[pos + 1:end:2]):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        pos = end
        answers.append(str(min_cover(adj, n)))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
