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
    table = TABLE
    open_table = OPEN_TABLE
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
        sp = grid.find(b"S")
        ep = grid.find(b"E")
        i = end
        size = len(grid)
        open_mask = int(grid.translate(table), 2)
        top = size - 1
        fa = 1 << (top - sp)
        fb = 1 << (top - ep)
        va = fa
        vb = fb
        unva = open_mask ^ fa
        unvb = open_mask ^ fb
        da = 0
        db = 0
        ca = 1
        cb = 1
        ans = -1
        expansions = 0
        switched = False
        while fa and fb:
            if ca <= cb:
                na = ((fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)) & unva
                da += 1
                if na & vb:
                    ans = da + db
                    break
                unva ^= na
                va |= na
                fa = na
                ca = na.bit_count()
            else:
                nb = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & unvb
                db += 1
                if nb & va:
                    ans = da + db
                    break
                unvb ^= nb
                vb |= nb
                fb = nb
                cb = nb.bit_count()
            expansions += 1
            if expansions >= 16 and ca <= 5 and cb <= 5:
                switched = True
                break
            if expansions == 32 and ca <= 12 and cb <= 12:
                switched = True
                break
            if expansions == 48 and ca + cb <= 44:
                switched = True
                break
            if expansions == 96 and ca + cb <= 80:
                switched = True
                break
        if switched:
            ans = cell_phase(grid, size, top, w, va, vb, fa, fb, da, db, open_table, table)
        append(str(ans))
    return ("\n".join(out) + "\n").encode()


def cell_phase(grid, size, top, w, va, vb, fa, fb, da, db, open_table, table):
    state = bytearray(w) + bytearray(grid.translate(open_table)) + bytearray(w)
    v = va
    while v:
        lsb = v & -v
        state[top - (lsb.bit_length() - 1) + w] = 2
        v ^= lsb
    v = vb
    while v:
        lsb = v & -v
        state[top - (lsb.bit_length() - 1) + w] = 3
        v ^= lsb
    la = []
    v = fa
    while v:
        lsb = v & -v
        la.append(top - (lsb.bit_length() - 1) + w)
        v ^= lsb
    lb = []
    v = fb
    while v:
        lsb = v & -v
        lb.append(top - (lsb.bit_length() - 1) + w)
        v ^= lsb
    while la and lb:
        if len(la) + len(lb) > 800:
            return bitset_resume(state, size, top, w, la, lb, da, db, table)
        if len(la) <= len(lb):
            if len(la) == 1:
                x = la[0]
                while True:
                    cand = -1
                    cnt = 0
                    y = x - 1
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt = 1
                    elif s == 3:
                        return da + 1 + db
                    y = x + 1
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 3:
                        return da + 1 + db
                    y = x - w
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 3:
                        return da + 1 + db
                    y = x + w
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 3:
                        return da + 1 + db
                    if cnt == 0:
                        la = []
                        break
                    if cnt > 1:
                        da += 1
                        la = []
                        y = x - 1
                        if state[y] == 1:
                            state[y] = 2
                            la.append(y)
                        y = x + 1
                        if state[y] == 1:
                            state[y] = 2
                            la.append(y)
                        y = x - w
                        if state[y] == 1:
                            state[y] = 2
                            la.append(y)
                        y = x + w
                        if state[y] == 1:
                            state[y] = 2
                            la.append(y)
                        break
                    da += 1
                    state[cand] = 2
                    x = cand
                continue
            da += 1
            nf = []
            app = nf.append
            for x in la:
                y = x - 1
                s = state[y]
                if s == 1:
                    state[y] = 2
                    app(y)
                elif s == 3:
                    return da + db
                y = x + 1
                s = state[y]
                if s == 1:
                    state[y] = 2
                    app(y)
                elif s == 3:
                    return da + db
                y = x - w
                s = state[y]
                if s == 1:
                    state[y] = 2
                    app(y)
                elif s == 3:
                    return da + db
                y = x + w
                s = state[y]
                if s == 1:
                    state[y] = 2
                    app(y)
                elif s == 3:
                    return da + db
            la = nf
        else:
            if len(lb) == 1:
                x = lb[0]
                while True:
                    cand = -1
                    cnt = 0
                    y = x - 1
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt = 1
                    elif s == 2:
                        return da + db + 1
                    y = x + 1
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 2:
                        return da + db + 1
                    y = x - w
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 2:
                        return da + db + 1
                    y = x + w
                    s = state[y]
                    if s == 1:
                        cand = y
                        cnt += 1
                    elif s == 2:
                        return da + db + 1
                    if cnt == 0:
                        lb = []
                        break
                    if cnt > 1:
                        db += 1
                        lb = []
                        y = x - 1
                        if state[y] == 1:
                            state[y] = 3
                            lb.append(y)
                        y = x + 1
                        if state[y] == 1:
                            state[y] = 3
                            lb.append(y)
                        y = x - w
                        if state[y] == 1:
                            state[y] = 3
                            lb.append(y)
                        y = x + w
                        if state[y] == 1:
                            state[y] = 3
                            lb.append(y)
                        break
                    db += 1
                    state[cand] = 3
                    x = cand
                continue
            db += 1
            nf = []
            app = nf.append
            for x in lb:
                y = x - 1
                s = state[y]
                if s == 1:
                    state[y] = 3
                    app(y)
                elif s == 2:
                    return da + db
                y = x + 1
                s = state[y]
                if s == 1:
                    state[y] = 3
                    app(y)
                elif s == 2:
                    return da + db
                y = x - w
                s = state[y]
                if s == 1:
                    state[y] = 3
                    app(y)
                elif s == 2:
                    return da + db
                y = x + w
                s = state[y]
                if s == 1:
                    state[y] = 3
                    app(y)
                elif s == 2:
                    return da + db
            lb = nf
    return -1


def bitset_resume(state, size, top, w, la, lb, da, db, table):
    sb = bytes(state[w:w + size])
    la = [x - w for x in la]
    lb = [x - w for x in lb]
    va = int(sb.translate(_mk(2)), 2)
    vb = int(sb.translate(_mk(3)), 2)
    open_mask = int(sb.translate(_mk_open()), 2)
    fa = 0
    for x in la:
        fa |= 1 << (top - x)
    fb = 0
    for x in lb:
        fb |= 1 << (top - x)
    unva = open_mask ^ va
    unvb = open_mask ^ vb
    ca = len(la)
    cb = len(lb)
    while fa and fb:
        if ca <= cb:
            na = ((fa << 1) | (fa >> 1) | (fa << w) | (fa >> w)) & unva
            da += 1
            if na & vb:
                return da + db
            unva ^= na
            va |= na
            fa = na
            ca = na.bit_count()
        else:
            nb = ((fb << 1) | (fb >> 1) | (fb << w) | (fb >> w)) & unvb
            db += 1
            if nb & va:
                return da + db
            unvb ^= nb
            vb |= nb
            fb = nb
            cb = nb.bit_count()
    return -1


_cache = {}


def _mk(code):
    t = _cache.get(code)
    if t is None:
        b = bytearray(b"0" * 256)
        b[code] = 49
        t = bytes(b)
        _cache[code] = t
    return t


def _mk_open():
    t = _cache.get(0)
    if t is None:
        b = bytearray(b"0" * 256)
        b[1] = 49
        b[2] = 49
        b[3] = 49
        t = bytes(b)
        _cache[0] = t
    return t


def main():
    data = None
    out_path = None
    try:
        names = os.listdir("/input")
        if names:
            name = names[0]
            with open("/input/" + name, "rb") as f:
                data = f.read()
            stem = name.rsplit(".", 1)[0]
            out_path = "/output/" + stem + ".out"
    except Exception:
        data = None
        out_path = None
    if data is None:
        data = sys.stdin.buffer.read()
    result = solve(data)
    if out_path is not None:
        with open(out_path, "wb") as f:
            f.write(result)
    else:
        sys.stdout.buffer.write(result)


if __name__ == "__main__":
    main()
