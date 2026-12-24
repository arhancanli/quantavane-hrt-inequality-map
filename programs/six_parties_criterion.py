"""Section 9, first program.  Applies the criterion of Theorem 2 to every row of a public list of six-party inequalities, exact integers.
Two lenses of kind g (A, D) and two of kind f (B, C), equal weights a_A = a_D = b_B = b_C = 1, minimum over real a_0, b_0 in closed form.
The list is not part of this repository.  It is the file data/n=6/facets.json of github.com/SergioHC95/Holographic-Entropy-Cone, commit
695490ac7799b6e1affe47dc0d9da7b81e8890e8 (partial by its own README): 88161 rows of 63 coefficients, S(I) ordered by size, then lexicographically.
Usage: python3 six_parties_criterion.py facets.json      (about 0.5 GB of memory)"""
import json, itertools, sys, hashlib
import numpy as np
raw = open(sys.argv[1], "rb").read(); ok = hashlib.sha256(raw).hexdigest() == "6a8b6f73930ad3791318da0a553f3765920842320f930e1c9bca5317acced9c6"
print("file is the one used in the paper:", ok); F = np.array(json.loads(raw), dtype=np.int32); del raw; L, full = 7, 127
SUB = [sum(1 << i for i in c) for k in range(1, 7) for c in itertools.combinations(range(6), k)]; sep = lambda I, p, r: (I >> p ^ I >> r) & 1
sb = np.ones(len(F), bool)
for p, r in itertools.combinations(range(L), 2): sb &= F[:, [j for j, I in enumerate(SUB) if sep(I, p, r)]].sum(1) == 0
print("rows", len(F), "| superbalanced", sb.sum()); bad = np.zeros(len(F), bool); positive = other = 0
for e, o in itertools.combinations(range(L), 2):
    rest = [p for p in range(L) if p not in (e, o)]; X = [(I if I >> e & 1 else full ^ I) & ~(1 << e) if sep(I, e, o) else -1 for I in SUB]; q = {}
    for k in (2, 3, 4):
        for s in itertools.combinations(rest, k): M = sum(1 << x for x in s); q[s] = F[:, [j for j, x in enumerate(X) if x >= 0 and x & M == M]].sum(1).astype(np.int64)
    g = lambda *s: q[tuple(sorted(s))]; positive += sum(((g(*s) > 0) & sb).sum() for s in itertools.combinations(rest, 2)); other += sum(((g(*s) > 0) & ~sb).sum() for s in itertools.combinations(rest, 2))
    for A, D in itertools.combinations(rest, 2):
        for B, C in itertools.combinations([p for p in rest if p not in (A, D)], 2):
            z = (g(A, B) == 0) & (g(A, C) == 0) & (g(D, B) == 0) & (g(D, C) == 0) & sb
            pAD, pBC = -g(A, D), -g(B, C); T = -(g(A, B, C) + g(D, B, C)); qB, qC = g(A, D, B), g(A, D, C); S = 2 * pAD + qB + qC; r = -pAD - qB - qC + g(A, B, C, D)
            # value = -q((a0+xA+xD)^2 (b0+2-xB-xC)^2) = 2 a0^2 pBC + 2(1+2a0) T + 2 b0^2 pAD + 2(1+2b0) S - 4r, minimised over a0 and b0, times pBC*pAD
            assert not (z & (((pBC == 0) & (T != 0)) | ((pAD == 0) & (S != 0)))).any()
            a = np.where(pBC > 0, 2 * T * pBC - 2 * T * T, 0); b = np.where(pBC > 0, pBC, 1); c = np.where(pAD > 0, 2 * S * pAD - 2 * S * S, 0); d = np.where(pAD > 0, pAD, 1)
            bad |= z & (a * d + c * b - 4 * r * b * d < 0)
rows = np.where(bad)[0]; h = hashlib.sha256(",".join(map(str, rows.tolist())).encode()).hexdigest()[:16]
print("cases q(x_P x_Q) > 0 (none is allowed for a superbalanced valid inequality):", positive, "| in the row that is not superbalanced (subadditivity):", other); print("rows violated by the criterion:", len(rows), "| sha256 of the list of row numbers:", h)
ok &= len(F) == 88161 and sb.sum() == 88160 and len(rows) == 32533 and h == "58bad7b73def81f5" and positive == 0; print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
