import os
import sys

_t = bytearray(b"1" * 256)
_t[35] = 48
_t[10] = 48
TABLE = bytes(_t)

_o = bytearray(256)
for _i in range(256):
    _o[_i] = 1
_o[35] = 0
_o[10] = 0
OPEN_TABLE = bytes(_o)


def greedy_monotone(grid, w, sp, ep, manhattan):
    sr, sc = divmod(sp, w)
    er, ec = divmod(ep, w)
    state = bytearray(grid.translate(OPEN_TABLE))
    state[sp] = 2
    dv = w if er > sr else -w
    dh = 1 if ec > sc else -1
    stack = [(sp, abs(er - sr), abs(ec - sc))]
    cap = 2 * manhattan + 50 if manhattan < 150 else 3 * manhattan + 80
    expansions = 0
    while stack:
        x, dr, dc = stack.pop()
        if x == ep:
            return manhattan
        expansions += 1
        if expansions > cap:
            return None
        if dr:
            y = x + dv
            if state[y] == 1:
                state[y] = 2
                stack.append((y, dr - 1, dc))
        if dc:
            y = x + dh
            if state[y] == 1:
                state[y] = 2
                stack.append((y, dr, dc - 1))
    return None


def graph_solve(grid, size, w, sp, ep, junction_mask):
    # compressed graph for near-chain mazes: nodes = junction cells + S + E,
    # edges = corridor chains with step lengths; Dijkstra over nodes.
    from heapq import heappush, heappop
    state = bytearray(w) + bytearray(grid.translate(OPEN_TABLE)) + bytearray(w)
    off = w
    is_node = bytearray(len(state))
    nodes = []
    node_id = {}
    top = size - 1
    v = junction_mask
    while v:
        lsb = v & -v
        pos = top - (lsb.bit_length() - 1)
        node_id[pos] = len(nodes)
        nodes.append(pos)
        is_node[pos + off] = 1
        v ^= lsb
    for p in (sp, ep):
        if p not in node_id:
            node_id[p] = len(nodes)
            nodes.append(p)
            is_node[p + off] = 1
    adj = [[] for _ in nodes]
    done = bytearray(len(state))
    for pos in nodes:
        x = pos + off
        i = node_id[pos]
        for y in (x - 1, x + 1, x - w, x + w):
            if state[y] != 1 or done[y]:
                continue
            prev = x
            cur = y
            steps = 1
            while not is_node[cur]:
                done[cur] = 1
                nxt = -1
                z = cur - 1
                if z != prev and state[z] == 1:
                    nxt = z
                else:
                    z = cur + 1
                    if z != prev and state[z] == 1:
                        nxt = z
                    else:
                        z = cur - w
                        if z != prev and state[z] == 1:
                            nxt = z
                        else:
                            z = cur + w
                            if z != prev and state[z] == 1:
                                nxt = z
                if nxt < 0:
                    break
                prev = cur
                cur = nxt
                steps += 1
            if is_node[cur]:
                j = node_id[cur - off]
                adj[i].append((j, steps))
                adj[j].append((i, steps))
    start = node_id[sp]
    goal = node_id[ep]
    dist = [-1] * len(nodes)
    dist[start] = 0
    pq = [(0, start)]
    while pq:
        d, u = heappop(pq)
        if d != dist[u]:
            continue
        if u == goal:
            return d
        for (vn, wgt) in adj[u]:
            nd = d + wgt
            if dist[vn] < 0 or nd < dist[vn]:
                dist[vn] = nd
                heappush(pq, (nd, vn))
    return -1


def cell_bi_solve(grid, size, w, sp, ep):
    # bidirectional cell BFS with corridor walking.
    # state: 0 wall, 1 open unvisited, 2 visited by A, 3 visited by B.
    # dep[x]: depth of the side that visited x (for exact meeting sums).
    state = bytearray(w) + bytearray(grid.translate(OPEN_TABLE)) + bytearray(w)
    off = w
    dep = [0] * len(state)
    sa = sp + off
    sb = ep + off
    state[sa] = 2
    state[sb] = 3
    fa = [sa]
    fb = [sb]
    da = 0
    db = 0
    while fa and fb:
        if len(fa) <= len(fb):
            if len(fa) == 1:
                x = fa[0]
                while True:
                    cand = -1
                    cnt = 0
                    y = x - 1
                    s = state[y]
                    if s == 1:
                        cand = y; cnt = 1
                    elif s == 3:
                        return da + 1 + dep[y]
                    y = x + 1
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 3:
                        return da + 1 + dep[y]
                    y = x - w
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 3:
                        return da + 1 + dep[y]
                    y = x + w
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 3:
                        return da + 1 + dep[y]
                    if cnt == 0:
                        fa = []
                        break
                    if cnt > 1:
                        da += 1
                        nf = []
                        y = x - 1
                        if state[y] == 1:
                            state[y] = 2; dep[y] = da; nf.append(y)
                        y = x + 1
                        if state[y] == 1:
                            state[y] = 2; dep[y] = da; nf.append(y)
                        y = x - w
                        if state[y] == 1:
                            state[y] = 2; dep[y] = da; nf.append(y)
                        y = x + w
                        if state[y] == 1:
                            state[y] = 2; dep[y] = da; nf.append(y)
                        fa = nf
                        break
                    da += 1
                    state[cand] = 2
                    dep[cand] = da
                    x = cand
                continue
            da += 1
            nf = []
            app = nf.append
            for x in fa:
                y = x - 1
                s = state[y]
                if s == 1:
                    state[y] = 2; dep[y] = da; app(y)
                elif s == 3:
                    return da + dep[y]
                y = x + 1
                s = state[y]
                if s == 1:
                    state[y] = 2; dep[y] = da; app(y)
                elif s == 3:
                    return da + dep[y]
                y = x - w
                s = state[y]
                if s == 1:
                    state[y] = 2; dep[y] = da; app(y)
                elif s == 3:
                    return da + dep[y]
                y = x + w
                s = state[y]
                if s == 1:
                    state[y] = 2; dep[y] = da; app(y)
                elif s == 3:
                    return da + dep[y]
            fa = nf
        else:
            if len(fb) == 1:
                x = fb[0]
                while True:
                    cand = -1
                    cnt = 0
                    y = x - 1
                    s = state[y]
                    if s == 1:
                        cand = y; cnt = 1
                    elif s == 2:
                        return db + 1 + dep[y]
                    y = x + 1
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 2:
                        return db + 1 + dep[y]
                    y = x - w
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 2:
                        return db + 1 + dep[y]
                    y = x + w
                    s = state[y]
                    if s == 1:
                        cand = y; cnt += 1
                    elif s == 2:
                        return db + 1 + dep[y]
                    if cnt == 0:
                        fb = []
                        break
                    if cnt > 1:
                        db += 1
                        nf = []
                        y = x - 1
                        if state[y] == 1:
                            state[y] = 3; dep[y] = db; nf.append(y)
                        y = x + 1
                        if state[y] == 1:
                            state[y] = 3; dep[y] = db; nf.append(y)
                        y = x - w
                        if state[y] == 1:
                            state[y] = 3; dep[y] = db; nf.append(y)
                        y = x + w
                        if state[y] == 1:
                            state[y] = 3; dep[y] = db; nf.append(y)
                        fb = nf
                        break
                    db += 1
                    state[cand] = 3
                    dep[cand] = db
                    x = cand
                continue
            db += 1
            nf = []
            app = nf.append
            for x in fb:
                y = x - 1
                s = state[y]
                if s == 1:
                    state[y] = 3; dep[y] = db; app(y)
                elif s == 2:
                    return db + dep[y]
                y = x + 1
                s = state[y]
                if s == 1:
                    state[y] = 3; dep[y] = db; app(y)
                elif s == 2:
                    return db + dep[y]
                y = x - w
                s = state[y]
                if s == 1:
                    state[y] = 3; dep[y] = db; app(y)
                elif s == 2:
                    return db + dep[y]
                y = x + w
                s = state[y]
                if s == 1:
                    state[y] = 3; dep[y] = db; app(y)
                elif s == 2:
                    return db + dep[y]
            fb = nf
    return -1


def bitset_solve(grid, size, w, sp, ep, open_mask, manhattan, density):
    top = size - 1
    fa = 1 << (top - sp)
    fb = 1 << (top - ep)
    va = fa
    vb = fb
    unva = open_mask ^ fa
    unvb = open_mask ^ fb
    da = 0
    db = 0
    # E-side probe: expand while frontier stays tiny (<=6, <=60 layers).
    # Death => unreachable (pocket/small component); reaching S => answer.
    # Growth => fall through to unidirectional bitset BFS from S.
    probe_layers = 0
    while fb and probe_layers < 60:
        nb = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & unvb
        db += 1
        probe_layers += 1
        if nb & va:
            return da + db
        unvb ^= nb
        vb |= nb
        fb = nb
        if fb.bit_count() > 6:
            break
    if not fb:
        return -1
    if density >= 0.90 and manhattan >= 20:
        ans = greedy_monotone(grid, w, sp, ep, manhattan)
        if ans is not None:
            return ans
    target = 1 << (top - ep)
    f = fa
    rem = unva
    d = 0
    par = manhattan & 1
    tiny = 0
    while f:
        f = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & rem
        d += 1
        if (d & 1) == par and f & target:
            return d
        rem ^= f
        if d >= 64 and (d & 3) == 0:
            if f.bit_count() <= 2:
                tiny += 1
                if tiny >= 8:
                    return cell_bi_solve(grid, size, w, sp, ep)
            else:
                tiny = 0
    return -1


def solve_maze(grid, r, c):
    w = c + 1
    size = len(grid)
    sp = grid.find(b"S")
    ep = grid.find(b"E")
    sr, sc = divmod(sp, w)
    er, ec = divmod(ep, w)
    manhattan = abs(sr - er) + abs(sc - ec)
    open_mask = int(grid.translate(TABLE), 2)
    open_count = open_mask.bit_count()
    if open_count < 600:
        top = size - 1
        target = 1 << (top - ep)
        f = 1 << (top - sp)
        rem = open_mask ^ f
        d = 0
        par = manhattan & 1
        while f:
            f = ((f << 1) | (f >> 1) | (f << w) | (f >> w)) & rem
            d += 1
            if (d & 1) == par and f & target:
                return d
            rem ^= f
        return -1
    density = open_count / (r * c)
    if open_count >= 3000 and density < 0.75:
        has_r = (open_mask >> 1) & open_mask
        has_l = (open_mask << 1) & open_mask
        has_d = (open_mask >> w) & open_mask
        has_u = (open_mask << w) & open_mask
        junctions = (
            (has_l & has_r & (has_u | has_d))
            | (has_u & has_d & (has_l | has_r))
        )
        jc = junctions.bit_count()
        if jc * 30 <= open_count:
            return graph_solve(grid, size, w, sp, ep, junctions)
        if jc * 4 <= open_count:
            return cell_bi_solve(grid, size, w, sp, ep)
    return bitset_solve(grid, size, w, sp, ep, open_mask, manhattan, density)


def solve(data):
    n = len(data)
    i = 0
    t = 0
    while i < n and 48 <= data[i] <= 57:
        t = t * 10 + data[i] - 48
        i += 1
    i += 1
    out = []
    append = out.append
    for _ in range(t):
        r = 0
        while 48 <= data[i] <= 57:
            r = r * 10 + data[i] - 48
            i += 1
        i += 1
        c = 0
        while 48 <= data[i] <= 57:
            c = c * 10 + data[i] - 48
            i += 1
        i += 1
        w = c + 1
        end = i + r * w
        if end > n:
            end = n
        grid = data[i:end]
        i = end
        append(str(solve_maze(grid, r, c)))
    return ("\n".join(out) + "\n").encode()


def main():
    data = None
    out_path = None
    try:
        names = os.listdir("/input")
        if names:
            name = names[0]
            with open("/input/" + name, "rb") as fh:
                data = fh.read()
            stem = name.rsplit(".", 1)[0]
            out_path = "/output/" + stem + ".out"
    except Exception:
        data = None
        out_path = None
    if data is None:
        data = sys.stdin.buffer.read()
    result = solve(data)
    if out_path is not None:
        with open(out_path, "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(result)


if __name__ == "__main__":
    main()
