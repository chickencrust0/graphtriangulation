import sys, json, time, platform, itertools
from collections import Counter
import networkx as nx
from mpoly import *
from tribfs import triangulations, count_realizations

M = int(sys.argv[1]) if len(sys.argv) > 1 else 24
print("Python", platform.python_version(), "| networkx", nx.__version__)

SETS = all_sets(20)
print("\n1. Наборы S в {3,...,20} с E >= 1:", len(SETS))
print("   распределение по E:", dict(sorted(Counter(E_of(S) for S in SETS).items())))
print("   наибольшая грань по E:", {E: max(max(S) for S in SETS if E_of(S) == E) for E in range(1, 7)})
print("   max(S) <= 12 - E для всех S:", all(max(S) <= 12 - E_of(S) for S in SETS))
print("   без шестиугольников:", sum(6 not in S for S in SETS), "| с шестиугольниками:", sum(6 in S for S in SETS))

print("\n2. Верхняя оценка U_m (необходимые условия) и формула:")
U = {m: sum(necessary(S, m) for S in SETS) for m in range(1, M + 1)}
print("   ", " ".join(f"{m}:{U[m]}" for m in U))
print("    совпадение с формулой:", all(U[m] == formula(m) for m in U))
print("    min_m по семействам E:", {E: min_m(next(S for S in SETS if E_of(S) == E)) for E in range(1, 7)})


def trunc_tetra():
    G = nx.Graph()
    for i, j, k in itertools.permutations(range(4), 3):
        G.add_edge((i, j), (i, k))
        G.add_edge((i, j), (j, i))
    return G


def gyrobifastigium():
    return nx.Graph(["AB", "BC", "CD", "DA", "PQ", "AP", "DP", "BQ", "CQ", "RT", "AR", "BR", "CT", "DT"])


def tetra_cut2():
    return nx.Graph([("01", "10"), ("01", "02"), ("01", "03"), ("02", "03"), ("10", "12"), ("10", "13"),
                     ("12", "13"), ("02", "2"), ("03", "3"), ("12", "2"), ("13", "3"), ("2", "3")])


CLASSIC = [("тетраэдр", nx.tetrahedral_graph()), ("куб", nx.cubical_graph()), ("октаэдр", nx.octahedral_graph()),
           ("додекаэдр", nx.dodecahedral_graph()), ("икосаэдр", nx.icosahedral_graph()),
           ("усечённый тетраэдр", trunc_tetra()), ("гиробифастигиум", gyrobifastigium()),
           ("тетраэдр, усечённый при двух вершинах", tetra_cut2())]
print("\n3. Проверка на классических многогранниках:")
for name, P in CLASSIC:
    fv = face_vector(P)
    m = set(fv.values())
    S = tuple(fv)
    tag = f"S={S}, m={m.pop()}, E={E_of(S)}, K={K_of(S)}, min_m={min_m(S)}" if len(m) == 1 else "не m-многогранник"
    print(f"   {name}: V={P.number_of_nodes()}, рёбер={P.number_of_edges()}, f={fv}; {tag}")

print("\n4. Поиск реализаций (дуальный 3-связный планарный граф с заданными степенями):")
cert, fails, t0 = {}, [], time.time()
for m in range(1, M + 1):
    for no, S in enumerate(SETS, 1):
        if not necessary(S, m):
            continue
        D = [d for d in S for _ in range(m)]
        G = None
        for seed in range(1, 7):
            G = realize(D, seed)
            if G is not None:
                break
        if G is None and len(D) > 14:
            for seed in range(1, 21):
                G = realize_strong(D, seed)
                if G is not None:
                    break
        if G is not None and verify(G, D) and face_vector(dual(G)) == {d: m for d in S}:
            cert[f"{no}:{m}"] = sorted(G.edges())
        else:
            fails.append((no, S, m))
    L = sum(1 for k in cert if int(k.split(":")[1]) == m)
    print(f"   m={m:2d}: U_m={U[m]:2d}, построено L_m={L:2d}, время {time.time() - t0:7.1f} c", flush=True)

print("\n5. Исчерпывающая проверка для ненайденных случаев (n = число граней <= 14):")
TR = {}
proven = []
for no, S, m in fails:
    n = m * len(S)
    if n > 14:
        print(f"   №{no} S={S} m={m}: n={n} > 14, исчерпывающая проверка не выполнялась")
        continue
    if n not in TR:
        TR[n] = triangulations(n)
        print(f"   триангуляций сферы с {n} вершинами: {len(TR[n])}")
    c = count_realizations([d for d in S for _ in range(m)], TR[n])
    print(f"   №{no} S={S} m={m}: найдено реализаций {c}")
    if c == 0:
        proven.append((no, S, m))

print("\n6. Итог: m | U_m | |V_m|")
res = {}
for m in range(1, M + 1):
    bad = [x for x in fails if x[2] == m]
    unk = [x for x in bad if x not in proven]
    exact = U[m] - len(bad)
    res[m] = (U[m], exact, len(unk))
    print(f"   {m:2d} | {U[m]:2d} | {exact}" + (f" (+ не решено {len(unk)})" if unk else "") +
          ("" if not bad else "   исключения: " + ", ".join(f"№{no} {set(S)}" for no, S, _ in bad)))
json.dump({"cert": cert, "fails": fails, "proven": proven, "res": res}, open(f"results_{M}.json", "w"), ensure_ascii=False)
print("\nВсего сертификатов:", len(cert), "| время", round(time.time() - t0), "c")
