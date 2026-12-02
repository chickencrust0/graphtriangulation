import itertools, random, math
import networkx as nx


def E_of(S):
    return sum(6 - i for i in S)


def K_of(S):
    return sum(S)


def all_sets(nmax=20):
    res = []
    for r in range(1, nmax - 1):
        for S in itertools.combinations(range(3, nmax + 1), r):
            if E_of(S) >= 1:
                res.append(S)
    res.sort(key=lambda S: (E_of(S), [i in S for i in range(3, nmax + 1)]))
    return res


def necessary(S, m):
    return m * E_of(S) >= 12 and m * K_of(S) % 2 == 0


def min_m(S):
    m = 1
    while not necessary(S, m):
        m += 1
    return m


def formula(m):
    if m <= 5:
        return [0, 0, 2, 8, 24, 8][m]
    if m < 12:
        return 40 if m % 2 == 0 else 24
    return 62 if m % 2 == 0 else 24


class Tri:
    def __init__(self, n):
        k = n - 2
        self.rot = [[k + 1, (i + 1) % k, k, (i - 1) % k] for i in range(k)]
        self.rot += [list(range(k)), list(range(k - 1, -1, -1))]
        self.adj = [set(r) for r in self.rot]

    def wings(self, u, v):
        r = self.rot[u]
        j = r.index(v)
        return r[(j + 1) % len(r)], r[j - 1]

    @staticmethod
    def put(r, u, v, w):
        i, j = r.index(u), r.index(v)
        r.insert(i + 1 if (i + 1) % len(r) == j else j + 1, w)

    def flip(self, u, v):
        a, b = self.wings(u, v)
        self.rot[u].remove(v)
        self.rot[v].remove(u)
        self.adj[u].discard(v)
        self.adj[v].discard(u)
        self.put(self.rot[a], u, v, b)
        self.put(self.rot[b], u, v, a)
        self.adj[a].add(b)
        self.adj[b].add(a)
        return a, b


def emd(h, t):
    s = c = 0
    for x, y in zip(h, t):
        c += x - y
        s += abs(c)
    return s


def realize(D, seed=1, iters=300000):
    n = len(D)
    if n == 4:
        return nx.complete_graph(4) if sorted(D) == [3] * 4 else None
    rnd = random.Random(seed)
    T = Tri(n)
    t = [0] * (n + 1)
    for d in D:
        t[d] += 1
    E0 = sorted((u, v) for u in range(n) for v in T.adj[u] if u < v)
    rnd.shuffle(E0)
    X = set(E0[:3 * n - 6 - sum(D) // 2])
    xd = [0] * n
    for u, v in X:
        xd[u] += 1
        xd[v] += 1
    deg = lambda w: len(T.adj[w]) - xd[w]
    h = [0] * (n + 1)
    for v in range(n):
        h[deg(v)] += 1
    cost, temp, last, focus = emd(h, t), 0.6, -100, set()
    for it in range(iters):
        if cost == 0 and it - last >= 100:
            last = it
            G = nx.Graph(e for e in ((u, v) for u in range(n) for v in T.adj[u] if u < v) if e not in X)
            if not X or nx.node_connectivity(G) >= 3:
                return G
            focus = set(nx.minimum_node_cut(G)) if nx.is_connected(G) else set(G)
            focus |= {w for x in focus for w in T.adj[x]}
        u = rnd.randrange(n)
        v = rnd.choice(tuple(T.adj[u]))
        e2 = (min(u, v), max(u, v))
        if e2 in X:
            continue
        if X and rnd.random() < 0.35:
            near = [e for e in X if e[0] in focus or e[1] in focus] if focus and rnd.random() < 0.7 else None
            e1 = rnd.choice(near) if near else rnd.choice(tuple(X))
            ch = {}
            for w, s in ((e1[0], 1), (e1[1], 1), (e2[0], -1), (e2[1], -1)):
                ch[w] = ch.get(w, 0) + s
            if any(not 0 <= deg(w) + s <= n for w, s in ch.items()):
                continue
            for w, s in ch.items():
                h[deg(w)] -= 1
                h[deg(w) + s] += 1
                xd[w] -= s
            new = emd(h, t)
            if new <= cost or rnd.random() < math.exp((cost - new) / temp):
                X.discard(e1)
                X.add(e2)
                cost = new
            else:
                for w, s in ch.items():
                    h[deg(w)] -= 1
                    h[deg(w) - s] += 1
                    xd[w] += s
        else:
            a, b = T.wings(u, v)
            if a == b or b in T.adj[a]:
                continue
            vs = (u, v, a, b)
            for w in vs:
                h[deg(w)] -= 1
            T.flip(u, v)
            for w in vs:
                h[deg(w)] += 1
            new = emd(h, t)
            if new <= cost or rnd.random() < math.exp((cost - new) / temp):
                cost = new
            else:
                for w in vs:
                    h[deg(w)] -= 1
                T.flip(a, b)
                for w in vs:
                    h[deg(w)] += 1
        if it % 20000 == 19999:
            temp = max(0.15, temp * 0.9)
    return None


def faces(G):
    ok, emb = nx.check_planarity(G)
    F, seen = [], set()
    if ok:
        for u, v in emb.edges():
            if (u, v) not in seen:
                F.append(emb.traverse_face(u, v, mark_half_edges=seen))
    return ok, F


def verify(G, D):
    ok, F = faces(G)
    return (ok and sorted(d for _, d in G.degree()) == sorted(D) and nx.node_connectivity(G) >= 3
            and G.number_of_nodes() - G.number_of_edges() + len(F) == 2)


def dual(G):
    ok, F = faces(G)
    own = {}
    for i, f in enumerate(F):
        for j in range(len(f)):
            own[(f[j], f[(j + 1) % len(f)])] = i
    H = nx.Graph()
    for (u, v), i in own.items():
        H.add_edge(i, own[(v, u)])
    return H


def face_vector(P):
    ok, F = faces(P)
    c = {}
    for f in F:
        c[len(f)] = c.get(len(f), 0) + 1
    return dict(sorted(c.items()))


def gfaces(T, X):
    dl = lambda a, b: (min(a, b), max(a, b)) in X
    seen, F = set(), []
    for a in range(len(T.rot)):
        for b in T.rot[a]:
            if dl(a, b) or (a, b) in seen:
                continue
            f, x, y = [], a, b
            while (x, y) not in seen:
                seen.add((x, y))
                f.append(x)
                r = T.rot[y]
                k = r.index(x)
                while True:
                    k = (k - 1) % len(r)
                    if not dl(y, r[k]):
                        break
                x, y = y, r[k]
            F.append(f)
    return F


def violations(T, X):
    F = gfaces(T, X)
    bad = sum(len(f) - len(set(f)) for f in F)
    at = {}
    for i, f in enumerate(F):
        for v in set(f):
            at.setdefault(v, []).append(i)
    common = {}
    for v, fs in at.items():
        for i, j in itertools.combinations(fs, 2):
            common.setdefault((i, j), []).append(v)
    for (i, j), vs in common.items():
        if len(vs) > 2:
            bad += len(vs) - 2
        elif len(vs) == 2:
            u, w = vs
            if not all(any({f[q], f[q - 1]} == {u, w} for q in range(len(f))) for f in (F[i], F[j])):
                bad += 1
    return bad


def realize_strong(D, seed=1, iters=60000):
    n = len(D)
    rnd = random.Random(seed)
    T = Tri(n)
    t = [0] * (n + 1)
    for d in D:
        t[d] += 1
    E0 = sorted((u, v) for u in range(n) for v in T.adj[u] if u < v)
    rnd.shuffle(E0)
    X = set(E0[:3 * n - 6 - sum(D) // 2])

    def cost():
        h = [0] * (n + 1)
        for v in range(n):
            h[len(T.adj[v]) - sum(1 for w in T.adj[v] if (min(v, w), max(v, w)) in X)] += 1
        return 3 * emd(h, t) + violations(T, X)

    c, temp = cost(), 1.0
    for it in range(iters):
        if c == 0:
            G = nx.Graph(e for e in ((u, v) for u in range(n) for v in T.adj[u] if u < v) if e not in X)
            if nx.node_connectivity(G) >= 3:
                return G
        u = rnd.randrange(n)
        v = rnd.choice(tuple(T.adj[u]))
        e2 = (min(u, v), max(u, v))
        if e2 in X:
            continue
        if X and rnd.random() < 0.5:
            e1 = rnd.choice(tuple(X))
            X.discard(e1)
            X.add(e2)
            new = cost()
            if new <= c or rnd.random() < math.exp((c - new) / temp):
                c = new
            else:
                X.discard(e2)
                X.add(e1)
        else:
            a, b = T.wings(u, v)
            if a == b or b in T.adj[a]:
                continue
            T.flip(u, v)
            new = cost()
            if new <= c or rnd.random() < math.exp((c - new) / temp):
                c = new
            else:
                T.flip(a, b)
        if it % 2000 == 1999:
            temp = max(0.2, temp * 0.93)
    return None
