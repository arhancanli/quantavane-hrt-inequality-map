"""Theorem 4, second program.  Bit masks and linear programming with exact checks (functions of five_parties_lp.py); the families are coded again from
(2.3), (2.4) of arXiv:2401.13029.  Usage: python3 families_lp.py"""
import itertools
from five_parties_lp import norm, parse, perm, red, superbalanced, cmi, is_QE, QE, T1
def run(i, k, n): return [(i + t) % n for t in range(k)]
def mask(A, B, m): return sum(1 << i for i in A) | sum(1 << (m + j) for j in B)
def toric(m, n):
    d = {}
    for i in range(m):
        for j in range(n):
            for k, c in (((m + 1) // 2, 1), ((m - 1) // 2, -1)): s = mask(run(i, k, m), run(j, (n - 1) // 2, n), m); d[s] = d.get(s, 0) + c
    s = mask(range(m), [], m); d[s] = d.get(s, 0) - 1; return norm(d, m + n)
def projective(m):                                          # twice the inequality; terms with j = m written as S(A_1...A_m)
    d = {}
    def add(s, c): d[s] = d.get(s, 0) + c
    for i in range(1, m + 1):
        for j in range(1, m):
            for e in (0, 1): add(mask(run(i - 1, j, m), run(i + j + e - 1, m - j, m), m), 1)
        for j in range(1, m + 1): add(mask(run(i - 1, j - 1, m), run(i + j - 1, m - j, m), m), -2)
    add(mask(range(m), [], m), 2 * (m - 1)); return norm(d, 2 * m)
def restrict(d, keep):                                      # all other parties empty
    r = {}
    for m, c in d.items(): s = sum(1 << j for j, i in enumerate(keep) if m >> i & 1); r[s] = r.get(s, 0) + c
    return norm(r, len(keep))
def orbit(d, N): return {tuple(sorted(norm({perm(m, p): c for m, c in d.items()}, N).items())) for p in itertools.permutations(range(N))}
key = lambda d: tuple(sorted(d.items())); half = lambda d: {k: c // 2 for k, c in d.items()}
O = {k: orbit(norm(parse(T1[k]), 6), 6) for k in (4, 5, 7)}; ok = True
c = [key(toric(3, 3)) in O[5], key(toric(5, 1)) in O[4], key(half(projective(3))) in O[7]]; ok &= all(c); print("toric (3,3) = number 5, (5,1) = number 4, projective m = 3 = number 7:", c)
MMI = orbit(norm(parse(T1[2]), 4), 4); c = [key(toric(3, 1)) in MMI, key(half(projective(2))) in MMI]; ok &= all(c); print("control: toric (3,1) and projective m = 2 are monogamy:", c)
res = []; same = []
for m in range(3, 14, 2):
    for n in range(3, 14, 2):
        mu, nu = m // 2, n // 2; d = restrict(toric(m, n), [1, mu + 1, m + 1, m + nu + 1, 0, m]); res.append(is_QE(red(d, 6, 4, 5)) and superbalanced(d, 6)); same.append(key(d) in O[5])
ok &= all(res) and all(same); print("toric, m, n = 3..13, six non-empty parties: null reduction Q_E", all(res), "; the inequality itself is number 5", all(same))
for name, make, ms in (("cyclic", lambda m: toric(m, 1), (3, 5, 7)), ("projective", projective, (2, 3, 4))):
    for m in ms:
        d = make(m); N = m + 1 if name == "cyclic" else 2 * m; pairs = [(X, Y) for X, Y in itertools.combinations(range(N), 2) if name == "cyclic" or X in (0, m)]
        good = sum(cmi(red(d, N, X, Y), N - 2) for X, Y in pairs); ok &= good == len(pairs) and superbalanced(d, N)
        print("%s m = %d: %d parties, pairs tested %d%s, sums of CMI %d" % (name, m, N, len(pairs), "" if name == "cyclic" else " (all up to symmetry)", good))
d = toric(3, 3); n = [cmi(red(d, 6, X, Y), 4) for X, Y in itertools.combinations(range(6), 2)]; ok &= sum(n) == 6; print("control: toric (3,3), pairs whose reduction is a sum of CMI:", sum(n), "of 15")
print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
