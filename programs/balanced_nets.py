"""Section 14: the conditions (B1) and (B2) for the wedges of Corollary 22 and for vertices of three parties, in integers, with controls that must fail.
A static inequality is a dictionary {set of parties: coefficient}; the purifier O is a party that no set contains.  Standard library only.
Usage: python3 balanced_nets.py"""
import json
from itertools import combinations
O = "O"
def edge(Q, P, R):
    """(B1): sum of the coefficients of the regions that have the edge between P and R in their boundary"""
    return sum(c for X, c in Q.items() if (P in X) != (R in X))
def germs(Q, sectors):
    """(B2) at a vertex with one sector for each party in the list: {germ up to complement: sum of the coefficients}"""
    V = frozenset(sectors); s = {}
    for X, c in Q.items():
        G = X & V
        if G and G != V:                               # otherwise the vertex is not on the boundary of X
            k = min(G, V - G, key=lambda g: sorted(map(str, g))); s[k] = s.get(k, 0) + c
    return s
def balanced(Q, edges, vertices): return all(edge(Q, *e) == 0 for e in edges) and all(v == 0 for V in vertices for v in germs(Q, V).values())
def add(Q, X, c): Q[frozenset(X)] = Q.get(frozenset(X), 0) + c
def cyclic(m):
    """equation (cycQ): regions X_i of k+1 wedges, R_i of k wedges, and the union of all; m = 2k+1"""
    k = (m - 1) // 2; Q = {}; X = [frozenset((i + j) % m for j in range(k + 1)) for i in range(m)]; R = [frozenset((i + j) % m for j in range(k)) for i in range(m)]
    for x in X: add(Q, x, 1)
    for r in R: add(Q, r, -1)
    add(Q, range(m), -1); return Q, X, R
ok = True
def report(text, good):
    global ok; ok &= bool(good); print(("ok     " if good else "FAILED ") + text)
good = pairs = weights = True
for m in range(3, 42, 2):
    Q, X, R = cyclic(m); nb = [(j, (j + 1) % m) for j in range(m)]
    good &= balanced(Q, nb + [(j, O) for j in range(m)], [(a, b, O) for a, b in nb] + [tuple(range(m))]); weights &= sum(Q.values()) == -1
    pairs &= not any(x == r or x == frozenset(range(m)) | {O} - r for x in X for r in R)
report("wedges, m = 3, 5, ..., 41: (B1) on all segments and arcs, (B2) at the centre and at all vertices on the circle", good)
report("no region R_i of the smaller side equals a region X_j or its complement", pairs)
report("sum of the coefficients -1, the weight of the Euler numbers in the curvature form", weights)
laws = {}
for r in json.load(open("certificates.json")): laws[r["ineq"]] = {frozenset(p for p in range(r["L"]) if b >> p & 1): c for b, c in r["terms"]}, r["L"]
report("%d inequalities of certificates.json: (B1) for all pairs of parties" % len(laws), len(laws) >= 6 and all(edge(Q, a, b) == 0 for Q, L in laws.values() for a, b in combinations(range(L), 2)))
report("the same: (B2) at every vertex of three parties", all(v == 0 for Q, L in laws.values() for V in combinations(range(L), 3) for v in germs(Q, V).values()))
# controls
MMI = {}; [add(MMI, x, c) for x, c in (("AB", 1), ("BC", 1), ("CA", 1), ("A", -1), ("B", -1), ("C", -1), ("ABC", -1))]
g = germs(MMI, "ABCO"); report("control: MMI has (B1), and (B2) at vertices of three parties, but not at a point where A, B, C, O meet", all(edge(MMI, a, b) == 0 for a, b in combinations("ABCO", 2)) and all(v == 0 for V in combinations("ABCO", 3) for v in germs(MMI, V).values()) and sorted(g.values()) == [-1, -1, -1, -1, 1, 1, 1])
SSA = {}; [add(SSA, x, c) for x, c in (("AC", 1), ("BC", 1), ("C", -1), ("ABC", -1))]; report("control: strong subadditivity violates (B1) between A and B", edge(SSA, "A", "B") == 2)
Q = cyclic(5)[0]; report("control: five wedges with a sector of O at the centre violate (B2)", any(germs(Q, (0, 1, 2, 3, 4, O)).values()))
Q = dict(Q); Q[frozenset({0, 1})] -= 1; report("control: one changed coefficient is seen", not balanced(Q, [(j, (j + 1) % 5) for j in range(5)], [tuple(range(5))]))
print("RESULT ALL CHECKS PASSED" if ok else "RESULT CHECKS DID NOT PASS")
