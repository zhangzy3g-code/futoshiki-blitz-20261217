import os
import sys

# Futoshiki solver: bitmask domains (bit v set means value v is still
# possible), queue-driven propagation, hidden singles, MRV branching.
# Propagation rules:
#   * a cell reduced to one value removes that value from its row/column
#   * a < b trims a to values below b's maximum and b to values above
#     a's minimum, through empty cells as well as filled ones
#   * a value that fits in only one cell of a row/column goes there

_cache = {}


def tables(n):
    t = _cache.get(n)
    if t is None:
        peers = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + j for j in range(n) if j != c]
                ps += [i * n + c for i in range(n) if i != r]
                peers.append(tuple(ps))
        units = []
        for r in range(n):
            units.append(tuple(r * n + j for j in range(n)))
        for c in range(n):
            units.append(tuple(i * n + c for i in range(n)))
        t = (tuple(peers), tuple(units), (1 << (n + 1)) - 2)
        _cache[n] = t
    return t


def solve(n, grid, cons):
    peers, units, full = tables(n)
    m = n * n
    lt = [[] for _ in range(m)]   # lt[a]: cells that must exceed a
    gt = [[] for _ in range(m)]   # gt[b]: cells that must stay below b
    for a, b in cons:
        lt[a].append(b)
        gt[b].append(a)
    deg = [len(lt[i]) + len(gt[i]) for i in range(m)]
    max_deg = max(deg) if deg else 0
    dom0 = [full] * m
    seed = []
    seen = bytearray(m)
    for i, v in enumerate(grid):
        if v:
            dom0[i] = 1 << v
            if not seen[i]:
                seen[i] = 1
                seed.append(i)
    for a, b in cons:
        for i in (a, b):
            if not seen[i]:
                seen[i] = 1
                seed.append(i)

    def propagate(dom, queue):
        inq = bytearray(m)
        for i in queue:
            inq[i] = 1
        head = 0
        while True:
            while head < len(queue):
                c = queue[head]
                head += 1
                inq[c] = 0
                d = dom[c]
                if not d:
                    return None
                if d & (d - 1) == 0:
                    for p in peers[c]:
                        pd = dom[p]
                        if pd & d:
                            pd &= ~d
                            if not pd:
                                return None
                            dom[p] = pd
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                lo = (d & -d).bit_length() - 1
                hi = d.bit_length() - 1
                # c < b: b keeps only values above lo
                keep_b = ~((1 << (lo + 1)) - 1)
                for b in lt[c]:
                    bd = dom[b]
                    nb = bd & keep_b
                    if nb != bd:
                        if not nb:
                            return None
                        dom[b] = nb
                        if not inq[b]:
                            inq[b] = 1
                            queue.append(b)
                # a < c: a keeps only values below hi
                keep_a = (1 << hi) - 2
                for a in gt[c]:
                    ad = dom[a]
                    na = ad & keep_a
                    if na != ad:
                        if not na:
                            return None
                        dom[a] = na
                        if not inq[a]:
                            inq[a] = 1
                            queue.append(a)
                # c itself is trimmed by its neighbours' bounds
                nd = d
                for b in lt[c]:
                    nd &= (1 << (dom[b].bit_length() - 1)) - 2
                for a in gt[c]:
                    ad = dom[a]
                    nd &= ~((1 << ((ad & -ad).bit_length())) - 1)
                if nd != d:
                    if not nd:
                        return None
                    dom[c] = nd
                    if not inq[c]:
                        inq[c] = 1
                        queue.append(c)
            # hidden singles once the queue drains
            assigned = False
            for unit in units:
                ones = 0
                twos = 0
                for i in unit:
                    d = dom[i]
                    twos |= ones & d
                    ones |= d
                if ones != full:
                    return None
                hidden = ones & ~twos
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            if dom[i] != bit:
                                dom[i] = bit
                                assigned = True
                                if not inq[i]:
                                    inq[i] = 1
                                    queue.append(i)
                            break
            if not assigned:
                return dom

    def search(dom, queue):
        dom = propagate(dom, queue)
        if dom is None:
            return None
        best = -1
        best_key = None
        for i in range(m):
            d = dom[i]
            if d & (d - 1):
                key = (d.bit_count(), -deg[i])
                if best_key is None or key < best_key:
                    best_key = key
                    best = i
                    if key[0] == 2 and deg[i] == max_deg:
                        break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            child = dom[:]
            child[best] = bit
            got = search(child, [best])
            if got is not None:
                return got
        return None

    dom = search(dom0, seed)
    return [d.bit_length() - 1 for d in dom]


def main():
    data = None
    out_path = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            with open("/input/" + name, "rb") as f:
                data = f.read()
            out_path = "/output/" + name[:-3] + ".out"
            break
    if data is None:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    pos = 1
    lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        cons = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            cons.append((r1 * n + c1, r2 * n + c2))
        sol = solve(n, grid, cons)
        for r in range(n):
            lines.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    text = "\n".join(lines) + "\n"
    if out_path is not None:
        with open(out_path, "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
