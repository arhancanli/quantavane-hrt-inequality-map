"""Section 12: the cyclic inequalities for larger regions.  Exact: integers and formal entropies of a pure state; standard library only; no code shared with the other programs.
(a) moving a piece (Proposition on Q - Q'), inequalities 4 to 8 and cyclic ones, all ordered pairs of parties;
(b) the purifier in m pieces: the sum of conditional mutual informations equals Q term by term, m = 3, 5, ..., 13;
(c) one party in pieces: both forms of Q - Q', the monogamy defect that remains, the lower bounds for Q, the list of admissible pairs of neighbours;
(d) two functions that obey SSA and MMI in every instance: one is 1 on single parties and 2 on other unions, in the other A_3 is
    correlated only with A_2, A_4 and A_5 only with A_4, A_1; both have Q = -S(O);
(e) nested surfaces: the expansion of d(a,b) in the numbers alpha, and all five-party inequalities on random nested data.
Controls: a wrong order of the conditions in (b), a wrong recipient in (c), data without the inequalities in (e) must all be detected.   Usage: python3 cyclic_larger_regions.py"""
import itertools, random, re
from fractions import Fraction as Fr
def clean(d): return {k: v for k, v in d.items() if v}
class Pure:
    """formal entropies of a pure state with n elementary parts; a region is a bit mask"""
    def __init__(self, n): self.full = (1 << n) - 1
    def add(self, d, X, c):
        X = min(X, self.full ^ X)
        if X: d[X] = d.get(X, 0) + c
    def cmi(self, d, P, R, K, c=1):                         # c * I(P:R|K)
        assert not (P & R or P & K or R & K)
        for X, s in ((P | K, 1), (R | K, 1), (K, -1), (P | R | K, -1)): self.add(d, X, s * c)
def cyclic(m, A):
    """list of (region, coefficient); A = regions of A_1..A_m"""
    mu = m // 2; run = lambda i, k: sum(A[(i + t) % m] for t in range(k))
    return [(run(i, mu + 1), 1) for i in range(m)] + [(run(i, mu), -1) for i in range(m)] + [(sum(A), -1)]
FIVE = {4: "ABC+BCD+CDE+DEA+EAB>=AB+BC+CD+DE+EA+ABCDE",
 5: "ABC+ABD+ABE+ACD+ACE+ADE+BCE+BDE+CDE>=AB+AC+AD+BE+CE+DE+BCD+ABCE+ABDE+ACDE",
 6: "3ABC+3ABD+ABE+ACD+3ACE+ADE+BCD+BCE+BDE+CDE>=2AB+2AC+AD+AE+BC+2BD+2CE+DE+2ABCD+2ABCE+ABDE+ACDE",
 7: "2ABC+ABD+ABE+ACD+ADE+BCE+BDE>=AB+AC+AD+BC+BE+DE+ABCD+ABCE+ABDE", 8: "AD+BC+ABE+ACE+ADE+BDE+CDE>=A+B+C+D+AE+DE+BCE+ABDE+ACDE"}
def parse(s):
    out = []
    for side, sg in zip(s.split(">="), (1, -1)):
        for t in side.split("+"):
            k, w = re.match(r"(\d*)([A-E]+)$", t).groups(); out.append((sum(1 << "ABCDE".index(x) for x in w), sg * int(k or 1)))
    return out
def ssa_mmi(n, S):
    """least value of all elemental SSA terms and of all MMI terms for the function S on masks of n parties"""
    low = min(S(K | 1 << a) + S(K | 1 << b) - S(K) - S(K | 1 << a | 1 << b) for a, b in itertools.combinations(range(n), 2) for K in range(1 << n) if not K >> a & 1 and not K >> b & 1)
    for f in itertools.product(range(4), repeat=n):
        X = [sum(1 << i for i in range(n) if f[i] == t) for t in range(3)]
        if all(X): a, b, c = X; low = min(low, S(a | b) + S(b | c) + S(a | c) - S(a) - S(b) - S(c) - S(a | b | c))
    return low
def part_a():
    ok = True; n = 0; s7 = Pure(7); l = 1 << 6                                            # parts 0..5 = parties, 6 = the piece l
    for law in list(map(parse, FIVE.values())) + [cyclic(5, [1 << i for i in range(5)])]:
        for P, R in itertools.permutations(range(6), 2):
            before, after, change = {}, {}, {}
            for X, c in law:
                s7.add(before, X | l * (X >> P & 1), c); s7.add(after, X | l * (X >> R & 1), c)
                if (X >> P & 1) != (X >> R & 1):
                    J = X if X >> R & 1 else 63 ^ X
                    for Y, s in ((l, 1), (J, 1), (J | l, -1)): s7.add(change, Y, s * c)       # c * I(l:J)
            ok &= clean({k: before.get(k, 0) - after.get(k, 0) for k in before | after}) == clean(change); n += 1
    return ok, n
def part_b(m, wrong=False):
    mu = m // 2; s = Pure(2 * m); A = [1 << i for i in range(m)]; O = [1 << (m + i) for i in range(m)]; got, want = {}, {}
    for X, c in cyclic(m, A): s.add(want, X, c)
    for i in range(m):
        B = [A[j] | (O[j] if j < i else 0) for j in range(m)]; run = lambda a, k: sum(B[(a + t) % m] for t in range(k))
        for t in range(1, mu + 1): s.cmi(got, O[i], run(i - mu + t - 1, 1), run(i - mu + t, mu - (1 if wrong and t == 1 else 0)))
        s.cmi(got, O[i], run(i + mu + 1, mu), sum(O[i + 1:]), -1)
    return clean(got) == clean(want)
def part_c():
    s = Pure(7); A = [1 << i for i in range(5)]; O, l = 1 << 5, 1 << 6; Q = lambda B: (lambda d: ([s.add(d, X, c) for X, c in cyclic(5, B)], clean(d))[1])({}); one = lambda k, x: [a | (l if i == k else 0) for i, a in enumerate(x)]
    diff = lambda x, y: clean({k: x.get(k, 0) - y.get(k, 0) for k in x | y})
    def form(*terms):
        d = {}
        for P, R, K, c in terms: s.cmi(d, P, R, K, c)
        return clean(d)
    a1, a2, a3, a4, a5 = A; up = diff(Q(one(0, A)), Q(one(1, A))); down = diff(Q(one(0, A)), Q(one(4, A)))
    ok = up == form((l, O, a2 | a3, 1), (l, O, a2 | a3 | a4, -1)) == form((l, a4, a2 | a3, 1), (l, a4, a2 | a3 | O, -1))
    ok &= down == form((l, O, a5 | a4, 1), (l, O, a5 | a4 | a3, -1)) == form((l, a3, a5 | a4, 1), (l, a3, a5 | a4 | O, -1))
    d = {}                                                                             # A_1 empty: MMI for A_5, A_2, A_3A_4 (six parts are enough: l stands for A_1)
    for X, c in cyclic(5, [0, a2, a3, a4, a5]): Pure.add(s, d, X, c)
    e = {}; x, y, z = a2, a3 | a4, a5
    for X, c in ((x | y, 1), (y | z, 1), (x | z, 1), (x, -1), (y, -1), (z, -1), (x | y | z, -1)): s.add(e, X, c)
    ok &= clean(d) == clean(e)
    p = Pure(6); q, r = {}, {}                                                         # purity: I(1:O|234) = I(1:O|5), I(1:4|23O) = I(1:4|5) with A_1 = l
    p.cmi(q, a1, O, a2 | a3 | a4); p.cmi(r, a1, O, a5); ok &= clean(q) == clean(r); q, r = {}, {}; p.cmi(q, a1, a4, a2 | a3 | O); p.cmi(r, a1, a4, a5); ok &= clean(q) == clean(r)
    q, r = {}, {}; p.cmi(q, a1 | a2, O, a5); p.cmi(r, a2, O, a5); p.cmi(r, a1, O, a3 | a4); ok &= clean(q) == clean(r)   # two neighbours: chain rule and purity
    zones = [{2, 3, 4}, {2, 3, 0}, {5, 4, 3}, {5, 4, 0}]; bad = [z for z in itertools.combinations((0, 2, 3, 4, 5), 2) if not any(set(z) <= Z for Z in zones)]
    return ok, bad, diff(Q(one(0, A)), Q(one(2, A))) == up
def value(S): return sum(c * S(X) for X, c in cyclic(5, [1 << i for i in range(5)]))
def part_d():
    flat = lambda X: 0 if X in (0, 63) else 1 if bin(X).count("1") in (1, 5) else 2
    T = TWO; two = lambda X: T[min(X, 63 ^ X)] if X not in (0, 63) else 0
    I = lambda S, X, Y: S(X) + S(Y) - S(X | Y)
    return (ssa_mmi(6, flat), value(flat), flat(32)), (ssa_mmi(6, two), value(two), two(32), I(two, 4, 0b110001), I(two, 16, 0b100110)), ssa_mmi(6, lambda X: two(X) - (X in (6, 57)))   # I(A_3 : A_1 A_5 O), I(A_5 : A_2 A_3 O); control
def part_e(seed=3, trials=120):
    ok = True
    for N in range(4, 10):                                                             # expansion as a linear identity in the d(a,b)
        key = lambda a, b: (min(a % N, b % N), max(a % N, b % N))
        for a, b in itertools.combinations(range(N), 2):
            t = {}
            for i in range(a, b):
                for j in range(b, a + N):
                    for (p, q), c in (((i, j), 1), ((i + 1, j + 1), 1), ((i, j + 1), -1), ((i + 1, j), -1)):
                        if (p - q) % N: t[key(p, q)] = t.get(key(p, q), 0) + c
            ok &= clean(t) == {(a, b): 2}
    rnd = random.Random(seed); n = 8
    def match(T, d): return 0 if not T else min(d[T[0]][T[k]] + match(T[1:k] + T[k + 1:], d) for k in range(1, len(T)))
    def negatives(nested):
        bad = 0
        for _ in range(trials):
            d = [[0] * (n + 1) for _ in range(n + 1)]
            for i, j in itertools.combinations(range(n + 1), 2):
                w = rnd.choice((0, 0, 1, 2, 3)) if nested else rnd.randint(4, 8)
                if not nested: d[i][j] = d[j][i] = w; continue
                for a in range(n + 1):
                    for b in range(n + 1): d[a][b] += w * ((i < a <= j) != (i < b <= j))
            own = [rnd.randrange(6) for _ in range(n + 1)]
            for law in FIVE.values():
                tot = 0
                for X, c in parse(law):
                    x = [X >> o & 1 for o in own]; T = [a for a in range(1, n + 1) if x[a - 1] != x[a]]; tot += c * match(([0] if len(T) % 2 else []) + T, d)
                bad += tot < 0
        return bad
    return ok, negatives(True), negatives(False)
TWO = {sum(1 << int(c) - 1 for c in w): int(v) for w, v in (x.split(":") for x in
       "1:3 2:3 3:2 4:4 5:2 12:6 23:5 34:6 45:6 15:5 13:5 14:7 24:7 25:5 35:4 123:6 234:5 345:6 145:5 125:6 124:6 134:7 235:7 135:7 245:7 1234:4 1235:6 1245:4 1345:5 2345:5 12345:2".split())}
if __name__ == "__main__":
    good = []
    def say(text, ok): good.append(bool(ok)); print(text, "| ok" if ok else "| FAILED", flush=True)
    a, n = part_a(); say(f"(a) moving a piece: Q - Q' = sum c_J I(l:J), {n} cases", a)
    b = [part_b(m) for m in range(3, 14, 2)]; say(f"(b) purifier in m pieces, m = 3, ..., 13: identity {b}", all(b))
    w = [part_b(m, True) for m in range(3, 14, 2)]; say(f"    control, one condition shortened: identity {w}", not any(w))
    c, bad, wrong = part_c(); say("(c) one party in pieces: both forms, mirror image, defect of MMI, purity", c)
    say(f"    pairs of regions in none of the four zones of A_1: {bad} (0 = O)", bad == [(2, 5)]); say(f"    control, piece given to A_3 instead of A_2: identity {wrong}", not wrong)
    (l1, q1, s1), (l2, q2, s2, i3, i5), l3 = part_d(); say(f"(d) first function: least SSA or MMI term {l1}, Q = {q1}, S(O) = {s1}", l1 >= 0 and q1 == -s1 < 0)
    say(f"    second function: least SSA or MMI term {l2}, Q = {q2}, S(O) = {s2}, I(A3:A1A5O) = {i3}, I(A5:A2A3O) = {i5}", l2 >= 0 and q2 == -s2 < 0 and i3 == i5 == 0); say(f"    control, S(A2A3) lowered by one: least SSA or MMI term {l3}", l3 < 0)
    e, neg, con = part_e(); say("(e) nested surfaces: expansion of d(a,b), 4 to 9 points", e); say(f"    inequalities 4 to 8 on random nested data: {neg} negative values", neg == 0); say(f"    control, data without the inequalities: {con} negative values", con > 0)
    print("RESULT ALL CHECKS PASSED" if all(good) else "RESULT FAILED"); raise SystemExit(0 if all(good) else 1)
