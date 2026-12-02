import subprocess, itertools
from collections import Counter
import networkx as nx


def pairs(n):
    return [(i, j) for j in range(1, n) for i in range(j)]


def enc(n, E, idx):
    bits = [0] * (n * (n - 1) // 2 + 6)
    for u, v in E:
        bits[idx[(min(u, v), max(u, v))]] = 1
    s = [chr(63 + n)]
    for k in range(0, n * (n - 1) // 2, 6):
        b = bits[k:k + 6]
        s.append(chr(63 + (b[0] << 5 | b[1] << 4 | b[2] << 3 | b[3] << 2 | b[4] << 1 | b[5])))
    return "".join(s)


def dec(s):
    n = ord(s[0]) - 63
    P = pairs(n)
    adj = [set() for _ in range(n)]
    k = 0
    for ch in s[1:]:
        x = ord(ch) - 63
        for sh in range(5, -1, -1):
            if k < len(P) and x >> sh & 1:
                i, j = P[k]
                adj[i].add(j)
                adj[j].add(i)
            k += 1
    return n, adj


def tri_faces(n, adj):
    F = []
    for a in range(n):
        for b in adj[a]:
            for c in adj[a] & adj[b]:
                if a < b < c:
                    rest = [v for v in range(n) if v not in (a, b, c)]
                    seen, st = {rest[0]}, [rest[0]]
                    while st:
                        x = st.pop()
                        for y in adj[x] - seen - {a, b, c}:
                            seen.add(y)
                            st.append(y)
                    if len(seen) == n - 3:
                        F.append((a, b, c))
    return F


def canon(lines):
    r = subprocess.run(["nauty-labelg", "-q"], input="\n".join(lines) + "\n", capture_output=True, text=True)
    return r.stdout.split()


def triangulations(n):
    if n == 4:
        return [canon([enc(4, list(itertools.combinations(range(4), 2)), {p: q for q, p in enumerate(pairs(4))})])[0]]
    k = n - 2
    idx = {p: q for q, p in enumerate(pairs(n))}
    E = [(i, (i + 1) % k) for i in range(k)] + [(i, k) for i in range(k)] + [(i, k + 1) for i in range(k)]
    start = canon([enc(n, E, idx)])[0]
    seen, queue = {start}, [start]
    while queue:
        batch = []
        for g in queue:
            _, adj = dec(g)
            wing = {}
            for f in tri_faces(n, adj):
                for u, v in itertools.combinations(f, 2):
                    wing.setdefault((u, v), []).append(sum(f) - u - v)
            E0 = [(u, v) for u in range(n) for v in adj[u] if u < v]
            for (u, v), (x, y) in wing.items():
                if y not in adj[x]:
                    batch.append(enc(n, [e for e in E0 if e != (u, v)] + [(x, y)], idx))
        queue = [c for c in set(canon(batch)) if c not in seen]
        seen.update(queue)
    return sorted(seen)


def count_realizations(D, tris):
    n, cD = len(D), Counter(D)
    k = 3 * n - 6 - sum(D) // 2
    found = 0
    for g in tris:
        _, adj = dec(g)
        dg = [len(a) for a in adj]
        if sum((Counter(dg) - cD).values()) > 2 * k:
            continue
        E0 = [(u, v) for u in range(n) for v in adj[u] if u < v]
        for X in itertools.combinations(E0, k):
            d2 = dg[:]
            for u, v in X:
                d2[u] -= 1
                d2[v] -= 1
            if Counter(d2) == cD:
                G = nx.Graph(e for e in E0 if e not in X)
                if nx.node_connectivity(G) >= 3:
                    found += 1
                    break
    return found
