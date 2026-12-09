import os
import sys
import heapq

# Byte translation: '#' -> '0', everything else -> '1' (for bitset building).
_TR_BITS = bytes(48 if i == 35 else 49 for i in range(256))
# Byte translation: '#' -> 0, everything else -> 1 (for flat cell grids).
_TR_CELL = bytes(0 if i == 35 else 1 for i in range(256))


def _uni_bitset(open_mask, sbit, ebit, width, parity):
    """Lean unidirectional bitset BFS (two layers per turn).

    `unvis` holds the open cells not yet reached, so each layer is one
    expansion, one AND and one XOR. Returns distance or -1.
    """
    unvis = open_mask ^ sbit
    frontier = sbit
    dist = 0
    while frontier:
        frontier = (((frontier << 1) | (frontier >> 1)
                     | (frontier << width) | (frontier >> width))
                    & unvis)
        dist += 1
        if parity and (frontier & ebit):
            return dist
        unvis ^= frontier
        if not frontier:
            return -1
        frontier = (((frontier << 1) | (frontier >> 1)
                     | (frontier << width) | (frontier >> width))
                    & unvis)
        dist += 1
        if not parity and (frontier & ebit):
            return dist
        unvis ^= frontier
    return -1


def _e_probe(open_mask, sbit, ebit, width):
    """Expand from E while the frontier stays tiny.

    Returns a distance, -1 when the E component dies out, or None when
    the frontier grows and the caller should fall through.
    """
    vis = ebit
    frontier = ebit
    dist = 0
    while dist < 40:
        frontier = (((frontier << 1) | (frontier >> 1)
                     | (frontier << width) | (frontier >> width))
                    & open_mask) & ~vis
        dist += 1
        if not frontier:
            return -1
        if frontier & sbit:
            return dist
        if frontier.bit_count() > 6:
            return None
        vis |= frontier
    return None


def _greedy_monotone(rows, sr, sc, er, ec, manhattan):
    """DFS using only moves that shrink the Manhattan distance.

    Any monotone S->E walk has exactly `manhattan` steps, so reaching E
    proves optimality. Returns manhattan on success, None otherwise.
    """
    ncols = len(rows[0])
    seen = bytearray(len(rows) * ncols)
    rstep = 1 if er > sr else -1
    cstep = 1 if ec > sc else -1
    stack = [(sr, sc)]
    seen[sr * ncols + sc] = 1
    expansions = 0
    while stack:
        r, c = stack.pop()
        if r == er and c == ec:
            return manhattan
        expansions += 1
        if expansions > 6000:
            return None
        if r != er:
            nr = r + rstep
            if rows[nr][c] != 35 and not seen[nr * ncols + c]:
                seen[nr * ncols + c] = 1
                stack.append((nr, c))
        if c != ec:
            nc = c + cstep
            if rows[r][nc] != 35 and not seen[r * ncols + nc]:
                seen[r * ncols + nc] = 1
                stack.append((r, nc))
    return None


def _flat_grid(rows, nrows, width):
    """Padded flat 0/1 grid: wall border on all four sides.

    Real cell (r, c) sits at (r + 1) * width + c + 1, so neighbour
    steps of +-1 and +-width never leave the array.
    """
    grid = bytearray((nrows + 2) * width)
    for r in range(nrows):
        base = (r + 1) * width + 1
        grid[base:base + width - 2] = rows[r].translate(_TR_CELL)
    return grid


def _windowed_bfs(open_mask, total, width, nrows, sr, sc, er, ec, parity):
    """Bitset BFS inside a sliding row window around the wavefront.

    The window grows when the frontier touches an edge and sheds rows
    that are fully visited and clear of the frontier, so big-int cost
    tracks the wavefront band instead of the full grid. Shed rows hold
    no unvisited cells, so forgetting them cannot change any distance.
    """
    lo = sr - 4
    if lo < 0:
        lo = 0
    hi = sr + 4
    if hi > nrows - 1:
        hi = nrows - 1
    shift = total - (hi + 1) * width
    winbits = (hi - lo + 1) * width
    unvis = (open_mask >> shift) & ((1 << winbits) - 1)
    frontier = 1 << (total - 1 - (sr * width + sc + 1) - shift)
    unvis ^= frontier
    ebit = 0
    if lo <= er <= hi:
        ebit = 1 << (total - 1 - (er * width + ec + 1) - shift)
    dist = 0
    while frontier:
        frontier = (((frontier << 1) | (frontier >> 1)
                     | (frontier << width) | (frontier >> width))
                    & unvis)
        dist += 1
        if parity and (frontier & ebit):
            return dist
        unvis ^= frontier
        if not frontier:
            return -1
        frontier = (((frontier << 1) | (frontier >> 1)
                     | (frontier << width) | (frontier >> width))
                    & unvis)
        dist += 1
        if not parity and (frontier & ebit):
            return dist
        unvis ^= frontier
        if not frontier:
            return -1
        rmin = (total - 1 - (frontier.bit_length() - 1 + shift)) // width
        rmax = (total - 1
                - ((frontier & -frontier).bit_length() - 1 + shift)) \
            // width
        if rmax >= hi - 2 and hi < nrows - 1:
            step = nrows - 1 - hi
            if step > 10:
                step = 10
            shift -= step * width
            seg = (open_mask >> shift) & ((1 << (step * width)) - 1)
            frontier <<= step * width
            unvis = (unvis << (step * width)) | seg
            hi += step
            if lo <= er <= hi:
                ebit = 1 << (total - 1 - (er * width + ec + 1) - shift)
        if rmin <= lo + 2 and lo > 0:
            step = lo
            if step > 10:
                step = 10
            seg = (open_mask >> (total - lo * width)) \
                & ((1 << (step * width)) - 1)
            unvis |= seg << ((hi - lo + 1) * width)
            lo -= step
            if lo <= er <= hi:
                ebit = 1 << (total - 1 - (er * width + ec + 1) - shift)
        drop_top = rmin - 3 - lo
        if drop_top >= 6:
            keep = (hi - lo + 1 - drop_top) * width
            if not (unvis >> keep):
                unvis &= (1 << keep) - 1
                lo += drop_top
        drop_bot = hi - rmax - 3
        if drop_bot >= 6:
            segbits = drop_bot * width
            if not (unvis & ((1 << segbits) - 1)):
                shift += segbits
                unvis >>= segbits
                frontier >>= segbits
                hi -= drop_bot
                if lo <= er <= hi:
                    ebit = 1 << (total - 1
                                 - (er * width + ec + 1) - shift)
    return -1


def _junction_mask(open_mask, width):
    """Cells with at least three open neighbours, via bitset degree ops."""
    left = open_mask & (open_mask << 1)
    right = open_mask & (open_mask >> 1)
    up = open_mask & (open_mask << width)
    down = open_mask & (open_mask >> width)
    return ((left & right & (up | down))
            | (up & down & (left | right)))


def _compressed_edges(grid, width, node_index):
    """Walk each corridor once; returns adjacency as a list of edge lists.

    Corridor cells are marked as they are traced, so the far end never
    re-walks a chain: each chain contributes its edge in both directions
    from a single walk.
    """
    size = len(grid)
    is_node = bytearray(size)
    node_id = [-1] * size
    for idx, nid in node_index.items():
        is_node[idx] = 1
        node_id[idx] = nid
    adjacency = [[] for _ in range(len(node_index))]
    walked = bytearray(size)
    for idx, nid in node_index.items():
        for step in (-1, 1, -width, width):
            cur = idx + step
            if not grid[cur] or walked[cur]:
                continue
            if is_node[cur]:
                adjacency[nid].append((node_id[cur], 1))
                continue
            prev = idx
            weight = 1
            walked[cur] = 1
            direction = step
            while True:
                nb = cur + direction
                if grid[nb]:
                    nxt = nb
                else:
                    nxt = -1
                    for turn in (-1, 1, -width, width):
                        cand = cur + turn
                        if cand != prev and grid[cand]:
                            nxt = cand
                            direction = turn
                            break
                    if nxt < 0:
                        break
                prev = cur
                cur = nxt
                weight += 1
                if is_node[cur]:
                    adjacency[nid].append((node_id[cur], weight))
                    adjacency[node_id[cur]].append((nid, weight))
                    break
                walked[cur] = 1
    return adjacency


def _dijkstra(adjacency, start, goal, count):
    inf = 1 << 62
    dist = [inf] * count
    dist[start] = 0
    heap = [(0, start)]
    while heap:
        d, u = heapq.heappop(heap)
        if d != dist[u]:
            continue
        if u == goal:
            return d
        for v, w in adjacency[u]:
            nd = d + w
            if nd < dist[v]:
                dist[v] = nd
                heapq.heappush(heap, (nd, v))
    return -1


def _corridor_solve(rows, nrows, width, total, junction_mask, s_index,
                    e_index):
    grid = _flat_grid(rows, nrows, width)
    node_index = {}
    m = junction_mask
    while m:
        low = m & -m
        node_index[total - low.bit_length() + width] = len(node_index)
        m ^= low
    if s_index + width not in node_index:
        node_index[s_index + width] = len(node_index)
    if e_index + width not in node_index:
        node_index[e_index + width] = len(node_index)
    adjacency = _compressed_edges(grid, width, node_index)
    start = node_index[s_index + width]
    goal = node_index[e_index + width]
    return _dijkstra(adjacency, start, goal, len(node_index))


def _solve_maze(rows, nrows, ncols):
    width = ncols + 2
    total = nrows * width
    joined = b"".join(rows)
    s_flat = joined.find(83)
    e_flat = joined.find(69)
    sr, sc = divmod(s_flat, ncols)
    er, ec = divmod(e_flat, ncols)
    s_index = sr * width + sc + 1
    e_index = er * width + ec + 1
    sbit = 1 << (total - 1 - s_index)
    ebit = 1 << (total - 1 - e_index)
    parts = [b"0" + row.translate(_TR_BITS) + b"0" for row in rows]
    open_mask = int(b"".join(parts), 2)
    open_count = open_mask.bit_count()
    parity = (sr + sc + er + ec) & 1
    manhattan = abs(sr - er) + abs(sc - ec)

    if open_count < 600:
        return _uni_bitset(open_mask, sbit, ebit, width, parity)

    if open_count >= 3000 and open_count * 4 < nrows * ncols * 3:
        jmask = _junction_mask(open_mask, width)
        junctions = jmask.bit_count()
        if junctions * 4 <= open_count:
            return _corridor_solve(rows, nrows, width, total, jmask,
                                    s_index, e_index)

    probe = _e_probe(open_mask, sbit, ebit, width)
    if probe is not None:
        return probe

    if manhattan >= 20 and open_count * 10 >= nrows * ncols * 9:
        greedy = _greedy_monotone(rows, sr, sc, er, ec, manhattan)
        if greedy is not None:
            return greedy

    if nrows >= 70:
        return _windowed_bfs(open_mask, total, width, nrows, sr, sc, er,
                              ec, parity)
    return _uni_bitset(open_mask, sbit, ebit, width, parity)


def _solve_batch(data):
    lines = data.split(b"\n")
    count = int(lines[0])
    answers = []
    pos = 1
    for _ in range(count):
        dims = lines[pos].split()
        pos += 1
        nrows = int(dims[0])
        ncols = int(dims[1])
        rows = lines[pos:pos + nrows]
        pos += nrows
        answers.append(str(_solve_maze(rows, nrows, ncols)))
    return "\n".join(answers) + "\n"


def main():
    names = []
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        result = _solve_batch(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as handle:
            handle.write(result)
        return
    data = sys.stdin.buffer.read()
    if data.strip():
        sys.stdout.write(_solve_batch(data))


if __name__ == "__main__":
    main()
