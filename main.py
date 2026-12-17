import os

_BITS = tuple(1 << i for i in range(49))
_SHIFTS = tuple(i * 48 for i in range(48))
_MASK48 = (1 << 48) - 1


def _build_edge_table() -> dict[str, int]:
    """Map 'u v' -> (1 << (u*48 + v)) | (1 << (v*48 + u)) for carry-free C-level sum()."""
    ss = tuple(map(str, range(48)))
    ss_sp = tuple(s + " " for s in ss)
    p = [1 << i for i in range(2304)]
    table: dict[str, int] = {}
    for u in range(48):
        su = ss_sp[u]
        ru = u * 48
        for v in range(u + 1, 48):
            val = p[ru + v] | p[v * 48 + u]
            table[su + ss[v]] = val
            table[ss_sp[v] + ss[u]] = val
    return table


def solve_graph(n: int, m: int, adj: list[int]) -> int:
    """Exact maximum clique size for an undirected simple graph with 1 <= n <= 48."""
    if m == 0:
        return 1
    if m <= 2:
        return 2
    max_m = n * (n - 1) >> 1
    if m == max_m:
        return n
    if m == max_m - 1:
        return n - 1

    bits = _BITS
    deg = [av.bit_count() for av in adj]
    max_d = max(deg)
    if max_d <= 1:
        return 2
    if max_d == 2:
        for v in range(n):
            if deg[v] == 2:
                av = adj[v]
                b1 = av & -av
                if adj[b1.bit_length() - 1] & (av ^ b1):
                    return 3
        return 2

    forced = 0
    alive = (1 << n) - 1
    rem_n = n
    cur_adj = adj

    # Exact universal (deg == rem_n - 1) & degree-(rem_n - 2) vertex dominance reduction
    if max_d >= n - 2:
        changed = True
        while changed and rem_n > 0:
            changed = False
            tmp = alive
            while tmp:
                lsb = tmp & -tmp
                tmp ^= lsb
                v = lsb.bit_length() - 1
                av = adj[v] & alive
                d = av.bit_count()
                if d == rem_n - 1:
                    forced += 1
                    alive ^= lsb
                    rem_n -= 1
                    changed = True
                elif d == rem_n - 2:
                    u_bit = alive ^ lsb ^ av
                    forced += 1
                    alive ^= lsb | u_bit
                    tmp &= ~u_bit
                    rem_n -= 2
                    changed = True
        if not alive:
            return forced
        cur_adj = [av & alive for av in adj]
        deg = [av.bit_count() for av in cur_adj]
        if max(deg) == 0:
            return forced + 1

    if rem_n == n:
        order_desc = sorted(range(n), key=deg.__getitem__, reverse=True)
    else:
        order_desc = [v for v in range(n) if alive & bits[v]]
        order_desc.sort(key=deg.__getitem__, reverse=True)

    # Multi-seed greedy lower bound
    # Seed 1: highest-degree vertex
    s1 = order_desc[0]
    cand = cur_adj[s1]
    best = 1
    c1_mask = bits[s1]
    for u in order_desc:
        if deg[u] < best:
            break
        bu = bits[u]
        if cand & bu:
            best += 1
            c1_mask |= bu
            cand &= cur_adj[u]
            if not cand:
                break
    if best >= rem_n:
        return forced + best

    # Seed 2: highest-degree non-neighbor of s1 (catches planted cliques beside denser random blocks)
    m_nonnb = alive ^ cur_adj[s1] ^ bits[s1]
    s2 = -1
    if m_nonnb:
        for v in order_desc:
            if deg[v] < best:
                break
            if m_nonnb & bits[v]:
                s2 = v
                break
        if s2 >= 0:
            cand = cur_adj[s2]
            if cand.bit_count() + 1 > best:
                sz = 1
                for u in order_desc:
                    if deg[u] < best:
                        break
                    if cand & bits[u]:
                        sz += 1
                        cand &= cur_adj[u]
                        if not cand:
                            break
                if sz > best:
                    best = sz
                    if best >= rem_n:
                        return forced + best

    # Seed 3: highest-degree vertex outside c1_mask
    m_out = alive ^ c1_mask
    if s2 >= 0:
        m_out &= ~bits[s2]
    if m_out:
        s3 = -1
        for v in order_desc:
            if deg[v] < best:
                break
            if m_out & bits[v]:
                s3 = v
                break
        if s3 >= 0:
            cand = cur_adj[s3]
            if cand.bit_count() + 1 > best:
                sz = 1
                for u in order_desc:
                    if deg[u] < best:
                        break
                    if cand & bits[u]:
                        sz += 1
                        cand &= cur_adj[u]
                        if not cand:
                            break
                if sz > best:
                    best = sz
                    if best >= rem_n:
                        return forced + best

    # Iterative k-core peeling: O(1) skip if min degree >= best, else peel dead tail
    alive2 = alive
    if deg[order_desc[-1]] < best:
        dead = 0
        for i in range(len(order_desc) - 1, -1, -1):
            v = order_desc[i]
            if deg[v] < best:
                dead |= bits[v]
            else:
                break
        cur_deg = deg[:]
        while dead:
            alive2 ^= dead
            if not alive2:
                return forced + best
            new_dead = 0
            tmp = alive2
            while tmp:
                lsb = tmp & -tmp
                tmp ^= lsb
                v = lsb.bit_length() - 1
                lost = cur_adj[v] & dead
                if lost:
                    d = cur_deg[v] - lost.bit_count()
                    cur_deg[v] = d
                    if d < best:
                        new_dead |= lsb
            dead = new_dead
        k = alive2.bit_count()
        if k <= best:
            return forced + best
        order = [v for v in order_desc if alive2 & bits[v]]
        order.sort(key=cur_deg.__getitem__, reverse=True)
    else:
        cur_deg = deg
        k = rem_n
        order = order_desc

    # Post-kcore universal / degree-(k - 2) dominance reduction
    if cur_deg[order[0]] >= k - 2:
        p_forced = 0
        rem_k = k
        changed = True
        while changed and rem_k > 0:
            changed = False
            tmp = alive2
            while tmp:
                lsb = tmp & -tmp
                tmp ^= lsb
                v = lsb.bit_length() - 1
                av = cur_adj[v] & alive2
                d = av.bit_count()
                if d == rem_k - 1:
                    p_forced += 1
                    alive2 ^= lsb
                    rem_k -= 1
                    changed = True
                elif d == rem_k - 2:
                    u_bit = alive2 ^ lsb ^ av
                    p_forced += 1
                    alive2 ^= lsb | u_bit
                    tmp &= ~u_bit
                    rem_k -= 2
                    changed = True
        if p_forced:
            forced += p_forced
            best -= p_forced
            if not alive2:
                return forced + (best if best > 0 else 0)
            if best < 1:
                best = 1
            k = rem_k
            if k <= best:
                return forced + best
            order = [v for v in order if alive2 & bits[v]]
            cur_deg = cur_deg[:]
            for v in order:
                cur_deg[v] = (cur_adj[v] & alive2).bit_count()
            order.sort(key=cur_deg.__getitem__, reverse=True)
            if best == 1:
                if cur_deg[order[0]] == 0:
                    return forced + 1
                best = 2
                if k <= 2:
                    return forced + 2

    # Invariant: best >= 2 and k > best
    # Depth-0 first-fit greedy coloring in degree-descending order without relabeling
    col_masks: list[int] = []
    nc = 0
    for v in order:
        av = cur_adj[v]
        bv = bits[v]
        for ci in range(nc):
            if not (col_masks[ci] & av):
                col_masks[ci] |= bv
                break
        else:
            col_masks.append(bv)
            nc += 1

    if nc <= best:
        return forced + best

    # Fast cutoff before building comp1: single excess vertex in color class best + 1
    if nc == best + 1:
        cm_top = col_masks[best]
        if not (cm_top & (cm_top - 1)):
            if ((alive2 ^ cm_top) & cur_adj[cm_top.bit_length() - 1]).bit_count() < best:
                return forced + best

    # Adaptive sparse-complement relabeling ONLY on large dense cores with a wide coloring gap
    do_relabel = False
    if nc - best >= 3 and k >= 30:
        e2 = sum(cur_deg[v] for v in order)
        if e2 * 50 > 29 * k * (k - 1):  # density > 0.58
            do_relabel = True

    if do_relabel:
        full = (1 << k) - 1
        bit_map = [0] * (n + 1)
        pos_map = [0] * (n + 1)
        for idx, orig in enumerate(order):
            pos_map[orig + 1] = idx
            bit_map[orig + 1] = bits[idx]
        comp1 = [0] * (k + 1)
        seen = 0
        for idx in range(k):
            orig = order[idx]
            seen |= bits[orig]
            unseen = alive2 ^ seen
            non_nb = unseen ^ (unseen & cur_adj[orig])
            if non_nb:
                ci_m = comp1[idx + 1]
                bi = bits[idx]
                while non_nb:
                    lsb = non_nb & -non_nb
                    non_nb ^= lsb
                    bl = lsb.bit_length()
                    ci_m |= bit_map[bl]
                    comp1[pos_map[bl] + 1] |= bi
                comp1[idx + 1] = ci_m
        adj1 = [0] + [full ^ comp1[idx + 1] ^ bits[idx] for idx in range(k)]
        new_cols = []
        for ci in range(best, nc):
            cm = col_masks[ci]
            ncm = 0
            while cm:
                lsb = cm & -cm
                cm ^= lsb
                ncm |= bit_map[lsb.bit_length()]
            new_cols.append(ncm)
        avail = full
    else:
        full_n = (1 << n) - 1
        adj1 = [0] + cur_adj
        comp1 = [0] + [full_n ^ cur_adj[v] ^ bits[v] for v in range(n)]
        new_cols = col_masks[best:]
        avail = alive2

    # Exact Bitboard BBMC search (San Segundo / Tomita MCS)
    # Invariant on entry: |p| >= 3 and best >= depth + 1 (so kmin >= 1)
    def expand(p: int, depth: int, _adj1: list[int] = adj1, _comp1: list[int] = comp1) -> None:
        nonlocal best
        kmin = best - depth
        q = p
        if kmin == 1:
            c = q
            while c:
                lsb = c & -c
                q ^= lsb
                c &= _comp1[lsb.bit_length()]
            if not q:
                return
            # Non-empty q after 1st independent set guarantees an edge inside p -> clique of depth + 2
            best = depth + 2
            kmin = 2
            c = q
            while c:
                lsb = c & -c
                q ^= lsb
                c &= _comp1[lsb.bit_length()]
            if not q:
                return
        else:
            for _ in range(kmin):
                c = q
                while c:
                    lsb = c & -c
                    q ^= lsb
                    c &= _comp1[lsb.bit_length()]
                if not q:
                    return

        # Invariant here: best >= depth + 2 = nd + 1
        nd = depth + 1
        if not (q & (q - 1)):
            np = (p ^ q) & _adj1[q.bit_length()]
            if np & (np - 1):
                if nd + 2 > best:
                    b1 = np & -np
                    b2 = np ^ b1
                    if not (b2 & (b2 - 1)):
                        if _adj1[b1.bit_length()] & b2:
                            best = nd + 2
                    else:
                        expand(np, nd)
                elif nd + np.bit_count() > best:
                    expand(np, nd)
            return

        classes: list[int] = []
        while q:
            c = q
            cm = 0
            while c:
                lsb = c & -c
                cm |= lsb
                c &= _comp1[lsb.bit_length()]
            q ^= cm
            classes.append(cm)

        av_p = p
        col = kmin + len(classes)
        while classes:
            if depth + col <= best:
                return
            cm = classes.pop()
            av_p ^= cm
            while cm:
                v_bit = cm & -cm
                cm ^= v_bit
                np = av_p & _adj1[v_bit.bit_length()]
                if np & (np - 1):
                    if nd + 2 > best:
                        b1 = np & -np
                        b2 = np ^ b1
                        if not (b2 & (b2 - 1)):
                            if _adj1[b1.bit_length()] & b2:
                                best = nd + 2
                                if depth + col <= best:
                                    return
                        else:
                            expand(np, nd)
                            if depth + col <= best:
                                return
                    elif nd + np.bit_count() > best:
                        expand(np, nd)
                        if depth + col <= best:
                            return
            col -= 1

    # Root branching in descending color-class order
    col = nc
    while new_cols:
        if col <= best:
            break
        cm = new_cols.pop()
        avail ^= cm
        while cm:
            v_bit = cm & -cm
            cm ^= v_bit
            np = avail & adj1[v_bit.bit_length()]
            if np & (np - 1):
                if 3 > best:
                    b1 = np & -np
                    b2 = np ^ b1
                    if not (b2 & (b2 - 1)):
                        if adj1[b1.bit_length()] & b2:
                            best = 3
                            if col <= best:
                                return forced + best
                    else:
                        expand(np, 1)
                        if col <= best:
                            return forced + best
                elif 1 + np.bit_count() > best:
                    expand(np, 1)
                    if col <= best:
                        return forced + best
        col -= 1

    return forced + best


def solve_batch_bytes(raw: bytes) -> bytes:
    """Parse a full batch of undirected graphs and return exact max clique sizes."""
    bits = _BITS
    if len(raw) < 28000:
        nums = list(map(int, raw.split()))
        g = nums[0]
        pos = 1
        out: list[str] = []
        for _ in range(g):
            n = nums[pos]
            m = nums[pos + 1]
            pos += 2
            end = pos + (m << 1)
            if m == 0:
                out.append("1")
            elif m <= 2:
                out.append("2")
            else:
                max_m = n * (n - 1) >> 1
                if m == max_m:
                    out.append(str(n))
                elif m == max_m - 1:
                    out.append(str(n - 1))
                else:
                    adj = [0] * n
                    it = iter(nums[pos:end])
                    for u, v in zip(it, it):
                        adj[u] |= bits[v]
                        adj[v] |= bits[u]
                    out.append(str(solve_graph(n, m, adj)))
            pos = end
        return ("\n".join(out) + "\n").encode("ascii")

    # Medium / large batch: C-speed carry-free bit-matrix sum()
    edge_table = _build_edge_table()
    get = edge_table.__getitem__
    shifts = _SHIFTS
    mask = _MASK48
    lines = raw.decode("ascii").split("\n")
    g = int(lines[0])
    pos = 1
    out = []
    for _ in range(g):
        ns, ms = lines[pos].split()
        n = int(ns)
        m = int(ms)
        pos += 1
        end = pos + m
        if m == 0:
            out.append("1")
        elif m <= 2:
            out.append("2")
        else:
            max_m = n * (n - 1) >> 1
            if m == max_m:
                out.append(str(n))
            elif m == max_m - 1:
                out.append(str(n - 1))
            else:
                try:
                    mat = sum(map(get, lines[pos:end]))
                    adj = [(mat >> s) & mask for s in shifts[:n]]
                except KeyError:
                    adj = [0] * n
                    for ln in lines[pos:end]:
                        us, vs = ln.split()
                        u = int(us)
                        v = int(vs)
                        adj[u] |= bits[v]
                        adj[v] |= bits[u]
                out.append(str(solve_graph(n, m, adj)))
        pos = end
    return ("\n".join(out) + "\n").encode("ascii")


def main() -> None:
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for fn in sorted(os.listdir(in_dir)):
        if fn.endswith(".in"):
            with open(os.path.join(in_dir, fn), "rb") as f:
                raw = f.read()
            ans = solve_batch_bytes(raw)
            with open(os.path.join(out_dir, fn[:-3] + ".out"), "wb") as f:
                f.write(ans)


if __name__ == "__main__":
    main()
