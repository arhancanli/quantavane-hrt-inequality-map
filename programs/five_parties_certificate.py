"""Theorem 3, first program.  Sets of letters, no linear programming, no code shared with five_parties_lp.py.
Reads certificates.json.  For each inequality and each of its pairs (e,o) the file contains either a list of conditional mutual informations
[i, j, K, weight], meaning weight * I(i:j|K e), or a relabelling to Q_E.  The program builds the null reduction from the terms and expands the certificate.
An empty list means that the null reduction is zero.  Usage: python3 five_parties_certificate.py"""
import json, re
from fractions import Fraction
from collections import Counter
# Table 1 of arXiv:1903.09148, numbers 3 to 8, typed from the paper; each entry is (left side) - (right side) >= 0
TABLE = {3: "+ABC+ADE+BCDE-A-BC-DE-ABCDE",
         4: "+ABC+ABD+ACE+BDE+CDE-AB-AC-BD-CE-DE-ABCDE",
         5: "+ABC+ABD+ABE+ACD+ACE+ADE+BCE+BDE+CDE-AB-AC-AD-BE-CE-DE-BCD-ABCE-ABDE-ACDE",
         6: "+3ABC+3ABD+ABE+ACD+3ACE+ADE+BCD+BCE+BDE+CDE-2AB-2AC-AD-AE-BC-2BD-2CE-DE-2ABCD-2ABCE-ABDE-ACDE",
         7: "+2ABC+ABD+ABE+ACD+ADE+BCE+BDE-AB-AC-AD-BC-BE-DE-ABCD-ABCE-ABDE",
         8: "+AD+BC+ABE+ACE+ADE+BDE+CDE-A-B-C-D-AE-DE-BCE-ABDE-ACDE"}
def expand(items):
    s = Counter()
    for i, j, K, c in items:
        c = Fraction(c); K = frozenset(K); s[K | {i}] += c; s[K | {j}] += c; s[K] -= c; s[K | {i, j}] -= c
    return {k: v for k, v in s.items() if v}
def check(r):
    parties = frozenset(range(r["L"])); e, o = r["e"], r["o"]; q = Counter()
    for bits, c in r["terms"]:
        I = frozenset(p for p in parties if (bits >> p) % 2)
        if (e in I) != (o in I): q[(I if e in I else parties - I) - {e}] += c
    q = {k: v for k, v in q.items() if v}
    if "cmi" in r:
        if not all(Fraction(c) > 0 and i != j and not {i, j} & set(K) and not {e, o} & ({i, j} | set(K)) for i, j, K, c in r["cmi"]): return None
        return "sum of CMI" if expand(r["cmi"]) == q else None
    a, b, c, d = r["QE_ABCD"]                         # Q_E = I(A:D|BE) + I(A:D|CE) + I(B:C|E) - I(A:D|E)
    if {a, b, c, d} != set(parties) - {e, o}: return None
    return "Q_E" if expand([(a, d, [b], 1), (a, d, [c], 1), (b, c, [], 1), (a, d, [], -1)]) == q else None
D = json.load(open("certificates.json")); ok = True; count = Counter(); pairs = {}
for r in D:
    if r["ineq"].startswith("number"):
        k = int(r["ineq"].split()[1]); t = {}
        for sg, m, w in re.findall(r"([+-])(\d?)([A-E]+)", TABLE[k]): t[sum(1 << "ABCDE".index(x) for x in w)] = int(sg + (m or "1"))
        ok &= t == {b: c for b, c in r["terms"]}
        for x in range(6):                             # superbalance: the terms that separate two parties have coefficient sum zero
            for y in range(x): ok &= sum(c for b, c in t.items() if (b >> x) % 2 != (b >> y) % 2) == 0
    res = check(r); ok &= res is not None; count[r["ineq"], res] += 1; pairs.setdefault(r["ineq"], set()).add((r["e"], r["o"]))
    if res == "Q_E": count["pairs with Q_E, " + r["ineq"], "ABCDEO"[r["e"]] + "ABCDEO"[r["o"]]] += 1
for name, p in pairs.items(): ok &= len(p) == {6: 15, 8: 28, 10: 45}[next(r["L"] for r in D if r["ineq"] == name)]
for k in sorted(count): print(*k, count[k] if k[1] in ("sum of CMI", "Q_E") else "")
want = {(3, 15, 0), (4, 15, 0), (5, 6, 9), (6, 15, 0), (7, 15, 0), (8, 14, 1)}
ok &= {(k, count["number %d" % k, "sum of CMI"], count["number %d" % k, "Q_E"]) for k in TABLE} == want
# controls: a changed weight, and the certificate of one pair used for another pair, must be rejected
r = json.loads(json.dumps(next(r for r in D if r.get("cmi")))); r["cmi"][0][3] = "2"; c1 = check(r) is None
s = [r for r in D if r["ineq"] == "number 6"]; r = dict(s[0]); r["cmi"] = s[1]["cmi"]; c2 = check(r) is None
print("records", len(D), "| controls: changed weight rejected", c1, ", wrong pair rejected", c2); ok &= c1 and c2
print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
