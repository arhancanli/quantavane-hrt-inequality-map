"""Theorem 5.  Exact.  (1) The vector of part (c), and the function H1, (4.20) of arXiv:2608.25287: all instances of strong subadditivity and monogamy
for six pure parties, and the value W = -1.  (2) The algebra of part (a): W = L - L^2 on the vector of the cluster limit.  (3) W' is superbalanced, W is not.
Usage: python3 entropy_vector.py"""
import itertools, random
from fractions import Fraction as F
P = "ABCDEO"; everyone = frozenset(P); M, N = 100, 10
def own(I):
    if "O" in I: I = everyone - I
    a, b, c, d = (int(p in I) for p in "ABCD"); h = a * d * (1 - b) * (1 - c) + a * b + a * c + d * b + d * c
    return M + N * (a + b + c + d) - h if "E" in I else N * (a + b + c + d)
def H1(I):                                                  # labels 0, e, b, c, d there = E, A, D, B, C here
    if "O" in I: I = everyone - I
    return 6 if I in (frozenset("EBC"), frozenset("ABC")) else (0, 2, 4, 5, 6, 6)[len(I)]
sets = [frozenset(c) for k in range(0, 7) for c in itertools.combinations(P, k)]; ok = True
def cond(S, x, y, z=""): x, y, z = map(frozenset, (x, y, z)); return S(x | z) + S(y | z) - S(z) - S(x | y | z)
for name, S in (("own vector", own), ("H1 of 2608.25287", H1)):
    ssa = min(cond(S, x, y, z) for x in sets for y in sets if x and y and not x & y for z in sets if not z & (x | y))
    mmi = min(cond(S, x, y | z) - cond(S, x, y) - cond(S, x, z) for x in sets for y in sets if x and y and not x & y for z in sets if z and not z & (x | y))
    v = [cond(S, "A", "D", K) for K in ("E", "BE", "CE", "BCE")] + [cond(S, "B", "C", "E")]
    print(name, ": least SSA", ssa, ", least MMI", mmi, "| I(A:D|E), |BE, |CE, |BCE, I(B:C|E) =", v, "| I(A:D), I(B:C) =", cond(S, "A", "D"), cond(S, "B", "C")); ok &= ssa >= 0 and mmi >= 0 and v == [1, 0, 0, 0, 0]
random.seed(3)
for _ in range(300):
    l1, l2, l3 = (F(random.randint(1, 60), random.randint(1, 20)) for _ in range(3)); L = 1 / l1 + 1 / l2 + 1 / l3
    b = lambda xB, xC: -1 / l3 + (1 / l2 + 1 / l3) * (1 - xB) + (1 / l1 + 1 / l3) * (1 - xC); ok &= l1 * b(1, 0) ** 2 + l2 * b(0, 1) ** 2 + l3 * b(1, 1) ** 2 - b(0, 0) ** 2 == L - L * L
print("cluster vector gives L - L^2 for 300 random (l1,l2,l3):", ok)
def terms(l1, l2, l3, mu, completed):
    t = {}
    def add(w, x, y, z):
        for s, c in ((x + z, w), (y + z, w), (z, -w), (x + y + z, -w)):
            if s: t[frozenset(s)] = t.get(frozenset(s), 0) + c
    add(mu, "B", "C", "E"); add(l1, "A", "D", "BE"); add(l2, "A", "D", "CE"); add(l3, "A", "D", "BCE"); add(-1, "A", "D", "E")
    if completed: add(-(l1 + l2 + l3 - 1), "A", "D", ""); add(-mu, "B", "C", "")
    return t
sb = lambda t: all(sum(c for I, c in t.items() if (x in I) != (y in I)) == 0 for x, y in itertools.combinations(P, 2))
c = [sb(terms(4, 4, 4, 1, True)), sb(terms(1, 1, 0, 1, True)), not sb(terms(4, 4, 4, 1, False)), not sb(terms(1, 1, 0, 1, False))]; ok &= all(c)
print("W' superbalanced for (4,4,4,1) and (1,1,0,1), W and Q_E not:", c); print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
