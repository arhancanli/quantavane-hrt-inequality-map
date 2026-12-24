"""Theorem 3, second program.  Bit masks; each null reduction is decided by linear programming and the answer is checked in exact arithmetic:
either nonnegative rational weights that give the reduction as a sum of conditional mutual informations, or a function f on which all conditional
mutual informations are >= 0 and the reduction is < 0.  Does not read certificates.json.  Usage: python3 five_parties_lp.py"""
import re, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import linprog
T1 = {1: "A+B>=AB", 2: "AB+AC+BC>=A+B+C+ABC", 3: "ABC+ADE+BCDE>=A+BC+DE+ABCDE", 4: "ABC+ABD+ACE+BDE+CDE>=AB+AC+BD+CE+DE+ABCDE",
      5: "ABC+ABD+ABE+ACD+ACE+ADE+BCE+BDE+CDE>=AB+AC+AD+BE+CE+DE+BCD+ABCE+ABDE+ACDE",
      6: "3ABC+3ABD+ABE+ACD+3ACE+ADE+BCD+BCE+BDE+CDE>=2AB+2AC+AD+AE+BC+2BD+2CE+DE+2ABCD+2ABCE+ABDE+ACDE",
      7: "2ABC+ABD+ABE+ACD+ADE+BCE+BDE>=AB+AC+AD+BC+BE+DE+ABCD+ABCE+ABDE", 8: "AD+BC+ABE+ACE+ADE+BDE+CDE>=A+B+C+D+AE+DE+BCE+ABDE+ACDE"}
def norm(d, N):
    full = (1 << N) - 1; r = {}
    for m, c in d.items():
        if m >> (N - 1) & 1: m = full ^ m
        if m: r[m] = r.get(m, 0) + c
    return {m: c for m, c in r.items() if c}
def parse(s):
    d = {}
    for side, sg in zip(s.split(">="), (1, -1)):
        for t in side.split("+"):
            k, w = re.match(r"(\d*)([A-E]+)$", t).groups(); m = sum(1 << "ABCDE".index(x) for x in w); d[m] = d.get(m, 0) + sg * int(k or 1)
    return d
def perm(m, p): return sum(1 << p[i] for i in range(len(p)) if m >> i & 1)
def red(d, N, X, Y):
    rest = [i for i in range(N) if i not in (X, Y)]; full = (1 << N) - 1; q = {}
    for m, c in d.items():
        if (m >> X & 1) == (m >> Y & 1): continue
        if not m >> X & 1: m = full ^ m
        K = sum(1 << j for j, i in enumerate(rest) if m >> i & 1); q[K] = q.get(K, 0) + c
    return {k: c for k, c in q.items() if c}
def superbalanced(d, N): return all(sum(c for m, c in d.items() if (m >> i ^ m >> j) & 1) == 0 for i in range(N) for j in range(i))
_e = {}
def elementary(p):
    if p not in _e:
        _e[p] = [(a, b, K) for a, b in itertools.combinations(range(p), 2) for K in range(1 << p) if not K >> a & 1 and not K >> b & 1]
    return _e[p]
def cmi(q, p):
    """True if q is a sum of conditional mutual informations of p parties (given E), else False; both answers are checked exactly."""
    E = elementary(p); n = 1 << p; A = np.zeros((n, len(E)))
    for j, (a, b, K) in enumerate(E):
        for k, c in ((K | 1 << a, 1), (K | 1 << b, 1), (K, -1), (K | 1 << a | 1 << b, -1)): A[k, j] += c
    b = np.array([q.get(k, 0) for k in range(n)], float); r = linprog(np.ones(len(E)), A_eq=A, b_eq=b, bounds=(0, None), method="highs-ds")
    if r.status == 0:
        s = {}
        for (a, d, K), x in zip(E, (Fr(x).limit_denominator(24) for x in r.x)):
            assert x >= 0
            if x:
                for k, c in ((K | 1 << a, 1), (K | 1 << d, 1), (K, -1), (K | 1 << a | 1 << d, -1)): s[k] = s.get(k, 0) + c * x
        assert {k: c for k, c in s.items() if c} == q, "rounding"; return True
    r = linprog(b, A_ub=-A.T, b_ub=np.zeros(len(E)), bounds=(-6, 6), method="highs-ds"); f = [Fr(x).limit_denominator(24) for x in r.x]
    assert all(f[K | 1 << a] + f[K | 1 << d] - f[K] - f[K | 1 << a | 1 << d] >= 0 for a, d, K in E) and sum(c * f[k] for k, c in q.items()) < 0; return False
def _qe():
    d = {}
    for P, R, K, w in ((1, 8, 2, 1), (1, 8, 4, 1), (2, 4, 0, 1), (1, 8, 0, -1)):          # A, B, C, D = 1, 2, 4, 8
        for k, c in ((K | P, 1), (K | R, 1), (K, -1), (K | P | R, -1)): d[k] = d.get(k, 0) + c * w
    return {k: c for k, c in d.items() if c}
QE = _qe()
ORBIT = {tuple(sorted((perm(k, p) ^ f, c) for k, c in QE.items())) for p in itertools.permutations(range(4)) for f in (0, 15)}
def is_QE(q): return tuple(sorted(q.items())) in ORBIT
if __name__ == "__main__":
    ok = True; total = 0; names = "ABCDEO"; want = {2: (15, ""), 3: (15, ""), 4: (15, ""), 5: (6, "AB AC AD BE BO CE CO DE DO"), 6: (15, ""), 7: (15, ""), 8: (14, "EO")}
    for k, s in T1.items():
        d = norm(parse(s), 6); orbit = len({tuple(sorted(norm({perm(m, p): c for m, c in d.items()}, 6).items())) for p in itertools.permutations(range(6))}); total += orbit
        if k == 1: print("number 1: orbit", orbit); continue
        res = {names[X] + names[Y]: (lambda q: "CMI" if cmi(q, 4) else "QE" if is_QE(q) else "other")(red(d, 6, X, Y)) for X, Y in itertools.combinations(range(6), 2)}
        n = sum(v == "CMI" for v in res.values()); qe = " ".join(p for p, v in res.items() if v == "QE"); ok &= (n, qe) == want[k] and superbalanced(d, 6) and "other" not in res.values()
        print("number %d: orbit %d, superbalanced, sums of CMI %d of 15, equal to Q_E up to names: %s" % (k, orbit, n, qe or "none"))
    print("sum of the orbit lengths", total, "(372 in arXiv:1903.09148)"); ok &= total == 372
    ok &= red(norm(parse(T1[8]), 6), 6, 4, 5) == QE and not cmi({k: -c for k, c in QE.items()}, 4) and not cmi(QE, 4)
    print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
