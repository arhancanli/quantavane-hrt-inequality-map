"""Section 9, second program.  For the same public list (see six_parties_criterion.py) it looks for an explicit vector: S(I) = -(a0+xA+xD)^2 (b0+2-xB-xC)^2 for
the I that separate e from o, with 12 a0, 12 b0 even integers from -48 to 12, and 0 for the other I.  A row is counted if its value on such a vector is negative and its
values on the four cross products x_P x_Q are 0.  All numbers are integers below 2^53, so the arithmetic in double precision is exact.  No closed formula is used.
The hash of the row numbers must be the one of the first program.  Usage: python3 six_parties_vectors.py facets.json      (below 1 GB of memory)"""
import json, itertools, sys, hashlib
import numpy as np
F = np.array(json.load(open(sys.argv[1])), dtype=np.int32); subs = [frozenset(c) for k in range(1, 7) for c in itertools.combinations(range(6), k)]; everyone = frozenset(range(7)); grid = range(-48, 13, 2)
bad = np.zeros(len(F), bool)
for e, o in itertools.combinations(range(7), 2):
    ori = [(I if e in I else everyone - I) if (e in I) != (o in I) else None for I in subs]; rest = [p for p in range(7) if p not in (e, o)]
    zero = {s: F @ np.array([int(I is not None and set(s) <= I) for I in ori], np.int32) == 0 for s in itertools.combinations(rest, 2)}; z2 = lambda x, y: zero[tuple(sorted((x, y)))]
    for A, D in itertools.combinations(rest, 2):
        for B, C in itertools.combinations(sorted(set(rest) - {A, D}), 2):
            idx = np.where(z2(A, B) & z2(A, C) & z2(D, B) & z2(D, C) & ~bad)[0]
            if not len(idx): continue
            V = np.array([[0. if I is None else -float((a0 + 12 * (A in I) + 12 * (D in I)) ** 2 * (b0 + 12 * (B not in I) + 12 * (C not in I)) ** 2) for a0 in grid for b0 in grid] for I in ori])
            for s in range(0, len(idx), 4000): part = idx[s:s + 4000]; bad[part[((F[part].astype(np.float64) @ V) < 0).any(1)]] = True
sb = np.ones(len(F), bool)
for p, r in itertools.combinations(range(7), 2): sb &= F @ np.array([int((p in I) != (r in I)) for I in subs], np.int32) == 0
for k in np.where(bad & ~sb)[0]: print("not superbalanced, outside Theorem 2, not counted: row", k, {"".join("ABCDEF"[i] for i in sorted(I)): int(c) for I, c in zip(subs, F[k]) if c})
rows = np.where(bad & sb)[0]; h = hashlib.sha256(",".join(map(str, rows.tolist())).encode()).hexdigest()[:16]
print("superbalanced rows with an explicit violating vector:", len(rows), "of", len(F), "| sha256 of the list of row numbers:", h); print("RESULT ALL CHECKS PASSED" if len(rows) == 32533 and h == "58bad7b73def81f5" else "RESULT FAILED")
