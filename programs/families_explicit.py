"""Theorem 4, first program.  Sets, integers only, no linear programming, no code shared with families_lp.py.
(a) toric family, definition (4) of arXiv:2309.15145: with six non-empty parties the null reduction for (A_1,B_1) is Q_E, m, n = 3, 5, ..., 13;
(b) cyclic family (m,1): the explicit sums of conditional mutual informations of Section 6.2, all pairs, m = 3, 5, ..., 13;
(c) projective family, definition (6) there: the explicit tilings of Section 6.3, all pairs, m = 2, ..., 9.  Usage: python3 families_explicit.py"""
import itertools
from collections import Counter
def clean(c): return {k: v for k, v in c.items() if v}
def reduction(terms, e, o, everyone):
    r = Counter()
    for I, c in terms:
        if (e in I) != (o in I): r[frozenset((I if e in I else everyone - I) - {e})] += c
    return clean(r)
def cmi(P, R, K, r, w=1):                                   # w * I(P:R|K e) with sets P, R, K
    P, R, K = frozenset(P), frozenset(R), frozenset(K); assert P and R and not P & R and not (P | R) & K
    r[K | P] += w; r[K | R] += w; r[K] -= w; r[K | P | R] -= w
run = lambda s, i, k, m: {(s, (i + t) % m) for t in range(k)}
# (a), (b)
def toric(m, n):
    mu, nu = m // 2, n // 2; t = [(run("A", 0, m, m), -1)]
    for i in range(m):
        for j in range(n): t += [(run("A", i, mu + 1, m) | run("B", j, nu, n), 1), (run("A", i, mu, m) | run("B", j, nu, n), -1)]
    return t
QE = Counter()
for P, R, K, w in (("A", "D", "B", 1), ("A", "D", "C", 1), ("B", "C", "", 1), ("A", "D", "", -1)): cmi(P, R, K, QE, w)
QE = {"".join(sorted(k)): v for k, v in clean(QE).items()}; okT = True
for m in range(3, 14, 2):
    for n in range(3, 14, 2):
        everyone = run("A", 0, m, m) | run("B", 0, n, n); name = {("A", 1): "B", ("A", m // 2 + 1): "C", ("B", 1): "A", ("B", n // 2 + 1): "D"}; r = Counter()
        for X, c in reduction(toric(m, n), ("A", 0), ("B", 0), everyone).items(): r["".join(sorted(name[p] for p in X if p in name))] += c
        okT &= clean(r) == QE
print("toric, m, n = 3..13: null reduction with six non-empty parties equals Q_E:", okT)
okC = True; nC = 0
for m in range(3, 14, 2):
    k = m // 2; t = [(run("A", 0, m, m), -1)] + [x for i in range(m) for x in ((run("A", i, k + 1, m), 1), (run("A", i, k, m), -1))]
    O = ("O", 0); everyone = run("A", 0, m, m) | {O}
    for a in range(m):                                      # pair (A_a, O): L_j = runs of length k+1 that contain A_a, joined one after the other
        e = ("A", a); L = [run("A", a - j, k + 1, m) for j in range(k + 1)]; r = Counter()
        for j in range(k):
            U = set().union(*L[:j + 1]); cmi(U - L[j + 1], L[j + 1] - U, (U & L[j + 1]) - {e}, r); nC += 1
        okC &= clean(r) == reduction(t, e, O, everyone)
        for j in range(1, k + 1):                           # pair (A_a, A_{a+j}): sum over the ends s of I(A_{s-k} : O | A_{s-k+1} ... A_s)
            r = Counter()
            for s in range(a, a + j): cmi({("A", (s - k) % m)}, {O}, run("A", s - k + 1, k, m) - {e}, r); nC += 1
            okC &= clean(r) == reduction(t, e, ("A", (a + j) % m), everyone)
            r = Counter()                                   # the mirror image, pair (A_a, A_{a-j})
            for s in range(a - j + 1, a + 1): cmi({("A", (s + k) % m)}, {O}, run("A", s, k, m) - {e}, r); nC += 1
            okC &= clean(r) == reduction(t, e, ("A", (a - j) % m), everyone)
print("cyclic, m = 3..13, all pairs: explicit sums of CMI:", okC, "| number of CMI", nC)
# (c) projective.  Coordinates X = 2x, Y = 2y; a set R(x,y) for X <= Y <= X + 2m
def fam(m):
    A = lambda s, k: run("A", s - 1, k, m); B = lambda s, k: run("B", s - 1, k, m); t = [(A(1, m), -2)]
    for i in range(1, m + 1):
        for j in range(1, m + 1): t += [(A(i, j) | B(i + j - 1, m - j), 1), (A(i, j) | B(i + j, m - j), 1), (A(i, j - 1) | B(i + j - 1, m - j), -2)]
    return t                                                # twice the inequality
def R(X, Y, m):
    if Y == X + 2 * m: return {("A", k) for k in range(m)}
    s = set()
    for t in range(X + 1, X + 2 * m):
        if t % 2 == 0: s |= {("A", t // 2 % m)} if t < Y else {("A", t // 2 % m), ("B", t // 2 % m)} if t == Y else {("B", t // 2 % m)}
    return s
def triangle(X, Y, T): return [(X - 2 * i, Y + 2 * j) for i in range(T // 2) for j in range(T // 2) if 2 * i + 2 * j <= T - 2]
okP = True; nP = 0
for m in range(2, 10):
    t = fam(m); everyone = {(s, k) for s in "AB" for k in range(m)}
    for e, o in itertools.combinations(sorted(everyone), 2):
        a, b = e[1], o[1]
        if e[0] != o[0]:
            g = (b - a) % m; squares = triangle(2 * a - 1, 2 * (a + g) + 1, 2 * (m - g - 1)) + triangle(2 * b, 2 * (b + (a - b) % m), 2 * g)
        elif e[0] == "A": squares = [(2 * b + 2 * i + 1, 2 * b + 2 * ((a - b) % m) + 2 * j) for i in range((a - b) % m) for j in range((b - a) % m)]
        else:
            squares = [(2 * a + 1 + 2 * i + 1, 2 * b + 1 + 2 * j) for i in range((b - a) % m) for j in range((a - b) % m)]
            squares = [(x, y + 2 * m * ((x - y) // (2 * m) + 1)) for x, y in squares]
        r = Counter()
        for X, Y in squares:                                # corners (X,Y), (X-1,Y), (X,Y+1), (X-1,Y+1); X - Y even: sign +, odd: sign -
            c = [(R(x, y, m), (x + y) % 2) for x in (X, X - 1) for y in (Y, Y + 1)]; plus = [s for s, p in c if p == 0]; Z, top = sorted((s for s, p in c if p), key=len)
            okP &= all(e in s and o not in s for s, _ in c) and Z == plus[0] & plus[1] and top == plus[0] | plus[1] and len(plus[0] - Z) == len(plus[1] - Z) == 1
            cmi(plus[0] - Z, plus[1] - Z, Z - {e}, r, 2); nP += 1
        okP &= clean(r) == reduction(t, e, o, everyone)
print("projective, m = 2..9, all pairs: explicit tilings by CMI:", okP, "| number of squares", nP)
print("RESULT ALL CHECKS PASSED" if okT and okC and okP else "RESULT FAILED")
