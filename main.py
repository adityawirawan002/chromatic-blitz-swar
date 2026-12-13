import os

_BIT = tuple(1 << i for i in range(32))
_BS = tuple(str(i).encode() for i in range(32))
_STR = tuple(str(i) for i in range(33))
_LP = None


def _get_lp():
    global _LP
    if _LP is None:
        bit = _BIT
        bs = _BS
        _LP = {
            bs[u] + b' ' + bs[v]: (u, bit[v], v, bit[u])
            for u in range(32)
            for v in range(32)
        }
    return _LP


def _edmonds_matching(n, adj):
    """Exact maximum matching size on graph with n <= 32 vertices (bitmask adj)."""
    match = [-1] * n
    unmatched = (1 << n) - 1
    bit = _BIT
    for u in range(n):
        bu = bit[u]
        if unmatched & bu:
            cand = adj[u] & unmatched
            if cand:
                v = (cand & -cand).bit_length() - 1
                match[u] = v
                match[v] = u
                unmatched ^= bu | bit[v]

    if unmatched.bit_count() < 2:
        cnt = 0
        for i in range(n):
            if match[i] > i:
                cnt += 1
        return cnt

    base = list(range(n))
    p = [-1] * n
    used = [False] * n
    blossom = [False] * n

    def lca(a, b):
        mark = 0
        while True:
            a = base[a]
            mark |= bit[a]
            if match[a] == -1:
                break
            a = p[match[a]]
        while True:
            b = base[b]
            if mark & bit[b]:
                return b
            b = p[match[b]]

    def mark_path(v, b, children):
        while base[v] != b:
            blossom[base[v]] = blossom[base[match[v]]] = True
            p[v] = children
            children = match[v]
            v = p[match[v]]

    def find_path(root):
        for i in range(n):
            used[i] = False
            p[i] = -1
            base[i] = i
        used[root] = True
        q = [root]
        qi = 0
        while qi < len(q):
            v = q[qi]
            qi += 1
            nb = adj[v]
            while nb:
                lsb = nb & -nb
                nb ^= lsb
                to = lsb.bit_length() - 1
                if base[v] == base[to] or match[v] == to:
                    continue
                if to == root or (match[to] != -1 and p[match[to]] != -1):
                    curbase = lca(v, to)
                    for i in range(n):
                        blossom[i] = False
                    mark_path(v, curbase, to)
                    mark_path(to, curbase, v)
                    for i in range(n):
                        if blossom[base[i]]:
                            base[i] = curbase
                            if not used[i]:
                                used[i] = True
                                q.append(i)
                elif p[to] == -1:
                    p[to] = v
                    if match[to] == -1:
                        return to
                    to = match[to]
                    used[to] = True
                    q.append(to)
        return -1

    for i in range(n):
        if match[i] == -1:
            v = find_path(i)
            while v != -1:
                pv = p[v]
                ppv = match[pv]
                match[v] = pv
                match[pv] = v
                v = ppv

    cnt = 0
    for i in range(n):
        if match[i] > i:
            cnt += 1
    return cnt


def _max_clique_fast(adj_b, all_mask, seed_bits=None):
    """Exact max clique (Tomita MCQ with greedy seed + color-threshold pruning)."""
    best_mask = 0
    best_len = 0
    get_a = adj_b.__getitem__
    if seed_bits is not None:
        for s in seed_bits:
            cm = s
            cl = 1
            c = all_mask & get_a(s)
            while c:
                b = c & -c
                cm |= b
                cl += 1
                c &= get_a(b)
            if cl > best_len:
                best_len = cl
                best_mask = cm
    else:
        seeds = all_mask
        for _ in range(3):
            if not seeds:
                break
            s = seeds & -seeds
            seeds ^= s
            cm = s
            cl = 1
            c = all_mask & get_a(s)
            while c:
                b = c & -c
                cm |= b
                cl += 1
                c &= get_a(b)
            if cl > best_len:
                best_len = cl
                best_mask = cm

    def expand(cand, cur_mask, cur_len):
        nonlocal best_len, best_mask
        need = best_len - cur_len
        rem = cand
        color = 0
        order_b = []
        order_c = []
        while rem:
            color += 1
            c_rem = rem
            if color > need:
                while c_rem:
                    lsb = c_rem & -c_rem
                    order_b.append(lsb)
                    order_c.append(color)
                    rem ^= lsb
                    c_rem &= ~(lsb | get_a(lsb))
            else:
                while c_rem:
                    lsb = c_rem & -c_rem
                    rem ^= lsb
                    c_rem &= ~(lsb | get_a(lsb))

        for idx in range(len(order_b) - 1, -1, -1):
            if cur_len + order_c[idx] <= best_len:
                return
            bv = order_b[idx]
            ncand = cand & get_a(bv)
            if ncand:
                if cur_len + 1 + ncand.bit_count() > best_len:
                    expand(ncand, cur_mask | bv, cur_len + 1)
            else:
                if cur_len + 1 > best_len:
                    best_len = cur_len + 1
                    best_mask = cur_mask | bv
            cand ^= bv

    expand(all_mask, 0, 0)
    return best_len, best_mask


def _dsatur_greedy_from_clique(adj_b, all_mask, clq_mask):
    """Ultra-fast SWAR DSATUR greedy upper bound seeded with exact max clique."""
    forb = []
    b0 = b1 = b2 = b3 = b4 = 0
    rem = all_mask ^ clq_mask
    used = 0
    get_a = adj_b.__getitem__
    t = clq_mask
    while t:
        lsb = t & -t
        t ^= lsb
        av = get_a(lsb)
        forb.append(av)
        used += 1
        carry = av & rem
        if carry:
            c0 = b0 & carry; b0 ^= carry
            c1 = b1 & c0;    b1 ^= c0
            c2 = b2 & c1;    b2 ^= c1
            c3 = b3 & c2;    b3 ^= c2
            b4 ^= c3

    while rem:
        cand = rem
        t = cand & b4
        if t: cand = t
        t = cand & b3
        if t: cand = t
        t = cand & b2
        if t: cand = t
        t = cand & b1
        if t: cand = t
        t = cand & b0
        if t: cand = t
        v_bit = cand & -cand
        rem ^= v_bit
        av = get_a(v_bit)
        for c in range(used):
            fc = forb[c]
            if not (fc & v_bit):
                forb[c] = fc | av
                carry = av & ~fc & rem
                if carry:
                    c0 = b0 & carry; b0 ^= carry
                    c1 = b1 & c0;    b1 ^= c0
                    c2 = b2 & c1;    b2 ^= c1
                    c3 = b3 & c2;    b3 ^= c2
                    b4 ^= c3
                break
        else:
            forb.append(av)
            used += 1
            carry = av & rem
            if carry:
                c0 = b0 & carry; b0 ^= carry
                c1 = b1 & c0;    b1 ^= c0
                c2 = b2 & c1;    b2 ^= c1
                c3 = b3 & c2;    b3 ^= c2
                b4 ^= c3
    return used


def _is_bipartite_b(adj_b, mask):
    get_a = adj_b.__getitem__
    rem = mask
    while rem:
        start = rem & -rem
        c0 = start
        c1 = 0
        front = start
        rem ^= start
        while front:
            nxt = 0
            t = front
            while t:
                lsb = t & -t
                t ^= lsb
                nxt |= get_a(lsb)
            nxt &= mask
            if nxt & c0:
                return False
            nxt &= rem
            c1 |= nxt
            rem ^= nxt
            c0, c1 = c1, c0
            front = nxt
    return True


def _can_k_color(ladj, full_mask, mask, k, clique_mask):
    """Exact k-colorability using Bitplane SWAR DSATUR + unit propagation + zero-impact dominance."""
    get_l = ladj.__getitem__
    changed = True
    while changed and mask:
        changed = False
        t = mask
        while t:
            lsb = t & -t
            t ^= lsb
            if (get_l(lsb) & mask).bit_count() < k:
                mask ^= lsb
                changed = True

    if not mask or mask.bit_count() <= k:
        return True

    if mask != full_mask:
        dadj = {}
        t = mask
        while t:
            lsb = t & -t
            t ^= lsb
            dadj[lsb] = get_l(lsb) & mask
        get_adj = dadj.__getitem__
    else:
        get_adj = get_l

    c_surv = clique_mask & mask
    c_len = c_surv.bit_count()
    if c_len > k:
        return False

    forb = [0] * k
    b0 = b1 = b2 = b3 = b4 = 0
    rem = mask ^ c_surv
    c_idx = 0
    t = c_surv
    while t:
        lsb = t & -t
        t ^= lsb
        av = get_adj(lsb)
        forb[c_idx] = av
        c_idx += 1
        carry = av & rem
        if carry:
            c0 = b0 & carry; b0 ^= carry
            c1 = b1 & c0;    b1 ^= c0
            c2 = b2 & c1;    b2 ^= c1
            c3 = b3 & c2;    b3 ^= c2
            b4 ^= c3

    k_minus_1 = k - 1

    if k <= 15:
        def dfs4(rem, used_c, b0, b1, b2, b3):
            undo = []
            while rem:
                cand = rem
                ms = 0
                t = cand & b3
                if t: cand = t; ms = 8
                t = cand & b2
                if t: cand = t; ms |= 4
                t = cand & b1
                if t: cand = t; ms |= 2
                t = cand & b0
                if t: cand = t; ms |= 1

                if ms >= k:
                    for uc, old_f in reversed(undo):
                        forb[uc] = old_f
                    return False

                v_bit = cand & -cand
                av = get_adj(v_bit)
                rem ^= v_bit

                if ms == k_minus_1:
                    if used_c == k_minus_1:
                        fc = forb[k_minus_1]
                        if not (fc & v_bit):
                            undo.append((k_minus_1, fc))
                            forb[k_minus_1] = fc | av
                            used_c = k
                            carry = av & ~fc & rem
                            if carry:
                                c0 = b0 & carry; b0 ^= carry
                                c1 = b1 & c0;    b1 ^= c0
                                c2 = b2 & c1;    b2 ^= c1
                                b3 ^= c2
                            continue
                    found = False
                    for c in range(k):
                        fc = forb[c]
                        if not (fc & v_bit):
                            undo.append((c, fc))
                            forb[c] = fc | av
                            if c >= used_c:
                                used_c = c + 1
                            carry = av & ~fc & rem
                            if carry:
                                c0 = b0 & carry; b0 ^= carry
                                c1 = b1 & c0;    b1 ^= c0
                                c2 = b2 & c1;    b2 ^= c1
                                b3 ^= c2
                            found = True
                            break
                    if not found:
                        for uc, old_f in reversed(undo):
                            forb[uc] = old_f
                        return False
                    continue

                av_rem = av & rem
                limit_c = used_c + 1 if used_c < k else k
                dom_c = -1
                for c in range(limit_c):
                    fc = forb[c]
                    if not (fc & v_bit) and (av_rem & ~fc) == 0:
                        dom_c = c
                        break
                if dom_c != -1:
                    fc = forb[dom_c]
                    undo.append((dom_c, fc))
                    forb[dom_c] = fc | av
                    if dom_c >= used_c:
                        used_c = dom_c + 1
                    continue

                for c in range(limit_c):
                    fc = forb[c]
                    if not (fc & v_bit):
                        forb[c] = fc | av
                        carry = av_rem & ~fc
                        if carry:
                            nb0 = b0 ^ carry; c0 = b0 & carry
                            nb1 = b1 ^ c0;    c1 = b1 & c0
                            nb2 = b2 ^ c1;    c2 = b2 & c1
                            nb3 = b3 ^ c2
                            ok = dfs4(rem, used_c + 1 if c == used_c else used_c, nb0, nb1, nb2, nb3)
                        else:
                            ok = dfs4(rem, used_c + 1 if c == used_c else used_c, b0, b1, b2, b3)
                        forb[c] = fc
                        if ok:
                            for uc, old_f in reversed(undo):
                                forb[uc] = old_f
                            return True

                for uc, old_f in reversed(undo):
                    forb[uc] = old_f
                return False

            for uc, old_f in reversed(undo):
                forb[uc] = old_f
            return True

        return dfs4(rem, c_len, b0, b1, b2, b3)

    def dfs5(rem, used_c, b0, b1, b2, b3, b4):
        undo = []
        while rem:
            cand = rem
            ms = 0
            t = cand & b4
            if t: cand = t; ms = 16
            t = cand & b3
            if t: cand = t; ms |= 8
            t = cand & b2
            if t: cand = t; ms |= 4
            t = cand & b1
            if t: cand = t; ms |= 2
            t = cand & b0
            if t: cand = t; ms |= 1

            if ms >= k:
                for uc, old_f in reversed(undo):
                    forb[uc] = old_f
                return False

            v_bit = cand & -cand
            av = get_adj(v_bit)
            rem ^= v_bit

            if ms == k_minus_1:
                found = False
                for c in range(k):
                    fc = forb[c]
                    if not (fc & v_bit):
                        undo.append((c, fc))
                        forb[c] = fc | av
                        if c >= used_c:
                            used_c = c + 1
                        carry = av & ~fc & rem
                        if carry:
                            c0 = b0 & carry; b0 ^= carry
                            c1 = b1 & c0;    b1 ^= c0
                            c2 = b2 & c1;    b2 ^= c1
                            c3 = b3 & c2;    b3 ^= c2
                            b4 ^= c3
                        found = True
                        break
                if not found:
                    for uc, old_f in reversed(undo):
                        forb[uc] = old_f
                    return False
                continue

            av_rem = av & rem
            limit_c = used_c + 1 if used_c < k else k
            dom_c = -1
            for c in range(limit_c):
                fc = forb[c]
                if not (fc & v_bit) and (av_rem & ~fc) == 0:
                    dom_c = c
                    break
            if dom_c != -1:
                fc = forb[dom_c]
                undo.append((dom_c, fc))
                forb[dom_c] = fc | av
                if dom_c >= used_c:
                    used_c = dom_c + 1
                continue

            for c in range(limit_c):
                fc = forb[c]
                if not (fc & v_bit):
                    forb[c] = fc | av
                    carry = av_rem & ~fc
                    if carry:
                        nb0 = b0 ^ carry; c0 = b0 & carry
                        nb1 = b1 ^ c0;    c1 = b1 & c0
                        nb2 = b2 ^ c1;    c2 = b2 & c1
                        nb3 = b3 ^ c2;    c3 = b3 & c2
                        nb4 = b4 ^ c3
                        ok = dfs5(rem, used_c + 1 if c == used_c else used_c, nb0, nb1, nb2, nb3, nb4)
                    else:
                        ok = dfs5(rem, used_c + 1 if c == used_c else used_c, b0, b1, b2, b3, b4)
                    forb[c] = fc
                    if ok:
                        for uc, old_f in reversed(undo):
                            forb[uc] = old_f
                        return True

            for uc, old_f in reversed(undo):
                forb[uc] = old_f
            return False

        for uc, old_f in reversed(undo):
            forb[uc] = old_f
        return True

    return dfs5(rem, c_len, b0, b1, b2, b3, b4)


def solve_component(adj_b, mask, is_full=False):
    n = mask.bit_count()
    if n <= 1:
        return n
    get_a = adj_b.__getitem__
    edge2 = 0
    univ = 0
    top1_d = top2_d = top3_d = -1
    top1_b = top2_b = top3_b = 0
    t = mask
    if is_full:
        while t:
            lsb = t & -t
            t ^= lsb
            d = get_a(lsb).bit_count()
            edge2 += d
            if d == n - 1:
                univ |= lsb
            if d > top1_d:
                top3_d, top3_b = top2_d, top2_b
                top2_d, top2_b = top1_d, top1_b
                top1_d, top1_b = d, lsb
            elif d > top2_d:
                top3_d, top3_b = top2_d, top2_b
                top2_d, top2_b = d, lsb
            elif d > top3_d:
                top3_d, top3_b = d, lsb
    else:
        while t:
            lsb = t & -t
            t ^= lsb
            d = (get_a(lsb) & mask).bit_count()
            edge2 += d
            if d == n - 1:
                univ |= lsb
            if d > top1_d:
                top3_d, top3_b = top2_d, top2_b
                top2_d, top2_b = top1_d, top1_b
                top1_d, top1_b = d, lsb
            elif d > top2_d:
                top3_d, top3_b = top2_d, top2_b
                top2_d, top2_b = d, lsb
            elif d > top3_d:
                top3_d, top3_b = d, lsb

    if edge2 == 0:
        return 1
    if univ:
        u_cnt = univ.bit_count()
        rem = mask ^ univ
        return u_cnt + (solve_component(adj_b, rem) if rem else 0)
    if n == 2:
        return 2
    if _is_bipartite_b(adj_b, mask):
        return 2

    max_e2 = n * (n - 1)
    if edge2 * 2 >= max_e2:
        unvisited = mask
        comp_masks = []
        while unvisited:
            start = unvisited & -unvisited
            comp = start
            front = start
            unvisited ^= start
            while front:
                lsb = front & -front
                front ^= lsb
                nnb = unvisited & ~get_a(lsb)
                if nnb:
                    comp |= nnb
                    front |= nnb
                    unvisited ^= nnb
            comp_masks.append(comp)

        if len(comp_masks) > 1:
            total = 0
            for cm in comp_masks:
                sz = cm.bit_count()
                if sz <= 2:
                    total += 1
                elif sz == 3:
                    any_e = False
                    tt = cm
                    while tt:
                        lb = tt & -tt
                        tt ^= lb
                        if get_a(lb) & cm:
                            any_e = True
                            break
                    total += 2 if any_e else 1
                else:
                    total += solve_component(adj_b, cm)
            return total

        bar_e2 = max_e2 - edge2
        if bar_e2 * 3 <= max_e2:
            verts = []
            t = mask
            while t:
                lsb = t & -t
                t ^= lsb
                verts.append(lsb)
            has_tri = False
            cadj_b = {vb: (mask ^ vb) & ~get_a(vb) for vb in verts}
            for vb in verts:
                cu = cadj_b[vb]
                nb = cu
                while nb:
                    lb = nb & -nb
                    nb ^= lb
                    if lb > vb and (cu & cadj_b[lb]):
                        has_tri = True
                        break
                if has_tri:
                    break
            if not has_tri:
                bit_to_i = {vb: i for i, vb in enumerate(verts)}
                cadj = [0] * n
                bit = _BIT
                for i, vb in enumerate(verts):
                    nb = cadj_b[vb]
                    m = 0
                    while nb:
                        lb = nb & -nb
                        nb ^= lb
                        m |= bit[bit_to_i[lb]]
                    cadj[i] = m
                return n - _edmonds_matching(n, cadj)

    # ZERO RELABELING! Work directly on ladj (or adj_b itself if is_full!)
    if is_full:
        ladj = adj_b
    else:
        ladj = {}
        t = mask
        while t:
            lsb = t & -t
            t ^= lsb
            ladj[lsb] = get_a(lsb) & mask

    seeds = [b for b in (top1_b, top2_b, top3_b) if b]
    lb, clq_mask = _max_clique_fast(ladj, mask, seeds)
    ub = _dsatur_greedy_from_clique(ladj, mask, clq_mask)
    if lb < 3:
        lb = 3
    if lb >= ub:
        return lb

    if ub - lb >= 2 and (max_e2 - edge2) * 3 <= max_e2:
        cadj_l = {b: (mask ^ b) & ~ladj[b] for b in ladj}
        alpha, _ = _max_clique_fast(cadj_l, mask)
        lb2 = (n + alpha - 1) // alpha
        if lb2 > lb:
            lb = lb2
            if lb >= ub:
                return lb

    work_mask = mask
    ladj_get = ladj.__getitem__
    changed = True
    while changed and work_mask:
        changed = False
        t = work_mask
        while t:
            lsb = t & -t
            t ^= lsb
            if (ladj_get(lsb) & work_mask).bit_count() < lb:
                work_mask ^= lsb
                changed = True
    if not work_mask or work_mask.bit_count() <= lb:
        return lb

    for k in range(lb, ub):
        if _can_k_color(ladj, mask, work_mask, k, clq_mask):
            return k
    return ub


def solve_graph(n, adj):
    if n <= 1:
        return n
    bit = _BIT
    all_mask = (1 << n) - 1
    adj_b = {bit[i]: adj[i] for i in range(n)}
    # Fast BFS from vertex 0
    comp = 1
    front = 1
    unvisited = all_mask ^ 1
    get_a = adj_b.__getitem__
    while front:
        lsb = front & -front
        front ^= lsb
        nb = get_a(lsb) & unvisited
        if nb:
            comp |= nb
            front |= nb
            unvisited ^= nb

    if not unvisited:
        return solve_component(adj_b, comp, True)

    comps = [comp]
    while unvisited:
        start = unvisited & -unvisited
        comp = start
        front = start
        unvisited ^= start
        while front:
            lsb = front & -front
            front ^= lsb
            nb = get_a(lsb) & unvisited
            if nb:
                comp |= nb
                front |= nb
                unvisited ^= nb
        comps.append(comp)

    comps.sort(key=int.bit_count, reverse=True)
    best = 1
    for cm in comps:
        if cm.bit_count() <= best:
            continue
        c = solve_component(adj_b, cm, False)
        if c > best:
            best = c
    return best


def _parse_and_solve(raw):
    lines = raw.splitlines()
    T = int(lines[0])
    idx = 1
    out = []
    use_lp = len(raw) > 512
    lp_get = _get_lp().__getitem__ if use_lp else None
    bit = _BIT
    str_tbl = _STR
    for _ in range(T):
        hdr = lines[idx].split()
        n = int(hdr[0])
        m = int(hdr[1])
        idx += 1
        if m == 0:
            out.append('1')
            continue
        if m == 1:
            out.append('2')
            idx += 1
            continue
        adj = [0] * n
        end = idx + m
        if use_lp:
            try:
                for u, bv, v, bu in map(lp_get, lines[idx:end]):
                    adj[u] |= bv
                    adj[v] |= bu
            except KeyError:
                adj = [0] * n
                for ln in lines[idx:end]:
                    ps = ln.split()
                    u = int(ps[0])
                    v = int(ps[1])
                    adj[u] |= bit[v]
                    adj[v] |= bit[u]
        else:
            for ln in lines[idx:end]:
                ps = ln.split()
                u = int(ps[0])
                v = int(ps[1])
                adj[u] |= bit[v]
                adj[v] |= bit[u]
        idx = end
        out.append(str_tbl[solve_graph(n, adj)])
    return '\n'.join(out) + '\n'


def main():
    in_dir = os.environ.get('MAKEFUN_INPUT_DIR', '/input')
    out_dir = os.environ.get('MAKEFUN_OUTPUT_DIR', '/output')
    if os.path.isdir(in_dir):
        files = [f for f in os.listdir(in_dir) if f.endswith('.in')]
        in_path = os.path.join(in_dir, files[0])
        out_path = os.path.join(out_dir, files[0][:-3] + '.out')
        raw = open(in_path, 'rb').read()
        res = _parse_and_solve(raw)
        with open(out_path, 'wb') as f:
            f.write(res.encode())
    else:
        import sys
        raw = sys.stdin.buffer.read()
        sys.stdout.write(_parse_and_solve(raw))


if __name__ == '__main__':
    main()
