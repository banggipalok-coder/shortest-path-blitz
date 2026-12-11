"""Shortest Path Blitz solver.

Exact shortest paths on a large sparse directed graph with non-negative
integer weights.  Input:  N M Q, then M edges u v w, then Q queries s t.
Output: exact distance per query, or -1 when unreachable.

Speed strategy (least CPU wins):
  * C-speed integer parsing (json scanner for large inputs, map for small)
  * CSR adjacency built by counting sort (no per-edge tuple objects)
  * packed-int heap entries (distance << shift | node): cheap comparisons
  * queries grouped by source with early stop once every target settles
  * bidirectional Dijkstra per pair when sources barely repeat
  * Dial bucket queue when edge weights are tiny (<= 3)
  * os._exit to skip interpreter teardown of millions of objects
"""

from itertools import accumulate
from os import _exit, read, write

try:
    from _heapq import heappop, heappush
except ImportError:  # pragma: no cover
    from heapq import heappop, heappush

_TR = bytes.maketrans(b" \n\r\t", b",,,,")


def parse_ints(data):
    if len(data) > 131072:
        try:
            from json import loads

            if b"\r" in data:  # CRLF would double the separators below
                data = data.replace(b"\r\n", b"\n").replace(b"\r", b"\n")
            return loads(b"[" + data.strip().translate(_TR) + b"]")
        except Exception:
            pass  # irregular spacing etc.: fall back to the robust parser
    return list(map(int, data.split()))


def build_csr(ints, n, m, src_off, dst_off):
    """Counting-sort edges into CSR.  Edge i fields start at 3+3*i."""
    head = [0] * (n + 2)
    i = 3 + src_off
    end = 3 + 3 * m
    while i < end:
        head[ints[i] + 1] += 1
        i += 3
    head = list(accumulate(head))
    to = [0] * m
    w = [0] * m
    cur = head[:]
    i = 3
    while i < end:
        u = ints[i + src_off]
        p = cur[u]
        to[p] = ints[i + dst_off]
        w[p] = ints[i + 2]
        cur[u] = p + 1
        i += 3
    return head, to, w


def grouped(head, to, w, n, by_src, ans, shift, mask, dial_c):
    INF = float('inf')
    pop = heappop
    push = heappush
    for s, targets in by_src.items():
        need = {t for t, _ in targets}
        dist = [INF] * (n + 1)
        dist[s] = 0
        remaining = len(need)
        if dial_c is not None:
            buckets = [[] for _ in range(dial_c + 1)]
            buckets[0].append(s)
            pending = 1
            cur = 0
            ring = dial_c + 1
            while pending and remaining:
                b = buckets[cur % ring]
                if not b:
                    cur += 1
                    continue
                u = b.pop()
                pending -= 1
                if dist[u] != cur:
                    continue
                if u in need:
                    remaining -= 1
                    if not remaining:
                        break
                a = head[u]
                for v, wt in zip(to[a:head[u + 1]], w[a:head[u + 1]]):
                    nd = cur + wt
                    if nd < dist[v]:
                        dist[v] = nd
                        buckets[nd % ring].append(v)
                        pending += 1
        else:
            heap = [s]  # packed (0 << shift) | s
            while heap:
                x = pop(heap)
                u = x & mask
                d = x >> shift
                if d != dist[u]:
                    continue
                if u in need:
                    remaining -= 1
                    if not remaining:
                        break
                a = head[u]
                for v, wt in zip(to[a:head[u + 1]], w[a:head[u + 1]]):
                    nd = d + wt
                    if nd < dist[v]:
                        dist[v] = nd
                        push(heap, (nd << shift) | v)
        for t, qi in targets:
            d = dist[t]
            ans[qi] = -1 if d == INF else d


def bidirectional(fwd, rev, n, pairs, ans, shift, mask):
    fhead, fto, fw = fwd
    rhead, rto, rw = rev
    INF = float('inf')
    pop = heappop
    push = heappush
    for (s, t), idxs in pairs.items():
        df = [INF] * (n + 1)
        db = [INF] * (n + 1)
        df[s] = 0
        db[t] = 0
        hf = [s]
        hb = [t]
        best = INF
        while hf and hb:
            if (hf[0] >> shift) + (hb[0] >> shift) >= best:
                break
            if hf[0] <= hb[0]:
                x = pop(hf)
                u = x & mask
                d = x >> shift
                if d != df[u]:
                    continue
                if d + db[u] < best:
                    best = d + db[u]
                a = fhead[u]
                for v, wt in zip(fto[a:fhead[u + 1]], fw[a:fhead[u + 1]]):
                    nd = d + wt
                    if nd < df[v]:
                        df[v] = nd
                        push(hf, (nd << shift) | v)
                        cand = nd + db[v]
                        if cand < best:
                            best = cand
            else:
                x = pop(hb)
                u = x & mask
                d = x >> shift
                if d != db[u]:
                    continue
                if d + df[u] < best:
                    best = d + df[u]
                a = rhead[u]
                for v, wt in zip(rto[a:rhead[u + 1]], rw[a:rhead[u + 1]]):
                    nd = d + wt
                    if nd < db[v]:
                        db[v] = nd
                        push(hb, (nd << shift) | v)
                        cand = nd + df[v]
                        if cand < best:
                            best = cand
        result = -1 if best == INF else best
        for qi in idxs:
            ans[qi] = result


def main():
    chunks = []
    while True:
        chunk = read(0, 1 << 20)
        if not chunk:
            break
        chunks.append(chunk)
    data = b"".join(chunks)
    if not data.strip():
        return
    # Fast path: Q == 0 needs no parsing of the edge list at all.
    first = data.split(b"\n", 1)[0].split()
    if len(first) >= 3 and first[2] == b"0":
        return
    ints = parse_ints(data)
    if len(ints) < 3:
        return
    n, m, q = ints[0], ints[1], ints[2]
    if q == 0:
        return
    ans = [-1] * q
    by_src = {}
    pairs = {}
    i = 3 + 3 * m
    pending = 0
    for qi in range(q):
        s, t = ints[i], ints[i + 1]
        i += 2
        if s == t:
            ans[qi] = 0
        else:
            pending += 1
            by_src.setdefault(s, []).append((t, qi))
            pairs.setdefault((s, t), []).append(qi)
    if pending and m:
        shift = max(1, (n + 1).bit_length())
        mask = (1 << shift) - 1
        distinct = len(by_src)
        # Bidirectional wins when sources barely repeat (each search then
        # explores a fraction of the graph); grouped single-source wins
        # when one search answers many queries.
        use_bidir = pending <= 4 * distinct and (distinct >= 2 or m >= 20000)
        fwd = build_csr(ints, n, m, 0, 1)
        if use_bidir:
            rev = build_csr(ints, n, m, 1, 0)
            bidirectional(fwd, rev, n, pairs, ans, shift, mask)
        else:
            max_w = max(ints[5:3 + 3 * m:3], default=0)
            dial_c = max_w if max_w <= 3 else None
            grouped(fwd[0], fwd[1], fwd[2], n, by_src, ans, shift, mask, dial_c)
    write(1, ("\n".join(map(str, ans)) + "\n").encode())


if __name__ == "__main__":
    main()
    _exit(0)
