"""Floating point checks of the formulas of Sections 3 and 4, n = D-2 = 2, 3, 4 and more.  They are not part of a proof.
(1) kernel K: L K = 0 and total mass one; (2) area density; (3) closed form of Theta_n against quadrature; (4) slope in ln(1/r) of the integral J for two close sources;
(5) the Fourier transform of Section 4.2; (6) J for the symmetric interlaced position: direct integral against the form (4.5).  Usage: python3 analysis_checks.py"""
import numpy as np
from math import gamma, pi, log, sqrt
from scipy.special import kv
ok = True; leg = np.polynomial.legendre.leggauss
cn = lambda n: gamma(n) / (pi ** ((n - 1) / 2) * gamma((n + 1) / 2)); sph = lambda k: 2 * pi ** ((k + 1) / 2) / gamma((k + 1) / 2)
Theta = lambda n: n * (n - 1) * (n + 1) ** 2 * cn(n) ** 2 * pi ** ((n - 1) / 2) * gamma((3 * n + 1) / 2) / gamma(2 * n)
x, w = leg(300); t = np.tan((x + 1) * pi / 4); wt = w * pi / 4 * (1 + t * t); th = (x + 1) * pi / 4; wth = w * pi / 4
for n in (2, 3, 4, 5):
    K = lambda p: p[0] ** (n + 1) / np.sum(p * p) ** n; p = np.r_[.7, (np.arange(n - 1) + 1) / 7]; h = 1e-3; I = np.eye(n) * h; d1 = (K(p + I[0]) - K(p - I[0])) / (2 * h)
    LK = sum((K(p + v) + K(p - v) - 2 * K(p)) / h ** 2 for v in I) - n / p[0] * d1; mass = cn(n) * sph(n - 2) * np.sum(wt * t ** (n - 2) * (1 + t * t) ** (-n)); ok &= abs(LK) < 1e-4 and abs(mass - 1) < 1e-10
rng = np.random.default_rng(5); worst = rest = 0
for n in (2, 3, 4, 5):
    for _ in range(200):
        a, b = rng.normal(size=(2, n)) * .05; P, Q = (b - a) / 2, (a + b) / 2; det = np.linalg.det(np.eye(n) + np.outer(P, P) - np.outer(Q, Q)); Pi = a @ b; m = sqrt((a @ a) * (b @ b))
        worst = max(worst, abs(det - ((1 - Pi / 2) ** 2 - m * m / 4))); rest = max(rest, abs(sqrt(det) - (1 - Pi / 2 - m * m / 8)) / m ** 3)
ok &= worst < 1e-13 and rest < .1; print("(1), (2) kernel and area density: %s, identity error %.0e, |remainder|/m^3 <= %.3f" % (ok, worst, rest))
for n in (2, 3, 4, 5, 6):
    q = cn(n) ** 2 * (n + 1) ** 2 * sph(n - 2) * np.sum(wth * np.cos(th) ** (3 * n) * np.sin(th) ** (n - 2) * ((n + 1) ** 2 - 4 * n * np.cos(th) ** 2)); ok &= abs(q / Theta(n) - 1) < 1e-10
    print("(3) D = %d: Theta = %.5f, quadrature %.5f" % (n + 2, Theta(n), q))
def J(n, a, d, b, c, lo, hi, ns, nt, nf):                   # int w (grad K_a . grad K_d)(grad K_b . grad K_c), four sources on a line, coordinates R = e^s, angles
    s, ws = leg(ns); s = (hi - lo) * (s + 1) / 2 + lo; ws = ws * (hi - lo) / 2; u, wu = leg(nt); u = (u + 1) * pi / 4; wu = wu * pi / 4; f, wf = leg(nf)
    if n == 2: fs, wfs = np.array([0., pi]), np.ones(2)
    else: fs, wfs = (f + 1) * pi / 2, wf * pi / 2 * np.sin((f + 1) * pi / 2) ** (n - 3) * sph(n - 3)
    tot = 0.
    for ph, wp in zip(fs, wfs):
        R = np.exp(s)[:, None]; z = R * np.cos(u); y1 = R * np.sin(u) * np.cos(ph); y2 = (R * np.sin(u) * np.sin(ph)) ** 2 if n > 2 else 0.
        def dot(p, q): A, B = z * z + (y1 - p) ** 2 + y2, z * z + (y1 - q) ** 2 + y2; return cn(n) ** 2 * z ** (2 * n) * (A * B) ** (-n - 1.) * (((n + 1) * A - 2 * n * z * z) * ((n + 1) * B - 2 * n * z * z) + 4 * n * n * z * z * ((y1 - p) * (y1 - q) + y2))
        tot += wp * np.sum(ws[:, None] * wu * R ** n * np.sin(u) ** (n - 2) * z ** (-n) * dot(a, d) * dot(b, c))
    return tot
for n in (2, 3, 4):
    v = [J(n, -1., 1., -r / 2, r / 2, -16., 7., 300, 60, 24) for r in (1e-3, 1e-4)]; sl = (v[1] - v[0]) / log(10); ok &= abs(sl / (cn(n) ** 2 * Theta(n)) - 1) < 5e-3
    print("(4) D = %d: slope of J in ln(1/r) %.4f, predicted c_n^2 Theta_n = %.4f" % (n + 2, sl, cn(n) ** 2 * Theta(n)))
for n in (2, 3, 4, 5, 6):
    m = n - 2; A = 1 + t * t; rel = []; G = sum(c * pi ** (m / 2) * gamma(p - m / 2) / gamma(p) * A ** (m / 2 - p) for c, p in ((1 - 1 / n, n), (-4, n + 1), (4, n + 2)))
    for k in (.5, 2., 4.): a, b = 2 * np.sum(wt * np.cos(k * t) * G), 2 * pi ** ((n - 1) / 2) / gamma(n + 2) * (k / 2) ** ((n + 1) / 2) * k * k * kv((n - 3) / 2, k); rel.append(abs(a / b - 1)); ok &= rel[-1] < 1e-3 and b > 0
    print("(5) D = %d: Fourier transform, k = 0.5, 2, 4: largest relative difference %.0e" % (n + 2, max(rel)))
u, wu = leg(40); s = np.tan((u + 1) * pi / 4); ws = wu * pi / 4 * (1 + s * s); Y1, Y2 = np.meshgrid(s, s, indexing="ij"); W = np.outer(ws, ws)
def geo(n, sg):                                             # int f(Q) h(Q') dmu, crossing angle with sine sqrt(1-sg^2)
    tot = 0.
    for r, wr in ([(0., 1.)] if n == 2 else zip(s, ws * sph(n - 3) * s ** (n - 3))):
        for sig in (1, -1): R2 = Y1 ** 2 + Y2 ** 2 + r * r; q = 1 + R2 - Y1 ** 2; p = 1 + R2 - (sg * sig * Y1 + sqrt(1 - sg * sg) * Y2) ** 2; tot += wr * np.sum(2 * W * q ** -n * ((1 - 2 / q) ** 2 - 1 / n) * p ** (-1. * n) / np.sqrt(1 + R2))
    return tot
a = 1 + sqrt(2)
for n in (2, 3, 4):
    d = J(n, -a, 1 / a, -1 / a, a, -9., 9., 240, 300 if n == 2 else 80, 60); g = (n * (n + 1)) ** 2 * cn(n) ** 4 * geo(n, 0.) / (a + 1 / a) ** (4 * n); oth = [geo(n, v) for v in (.5, .8)]; ok &= abs(d / g - 1) < 1e-3 and g > 0 and min(oth) > 0
    print("(6) D = %d: J at the symmetric interlaced position: direct %.5e, form (4.5) %.5e; other crossing angles positive: %s" % (n + 2, d, g, min(oth) > 0))
print("RESULT ALL CHECKS PASSED" if ok else "RESULT FAILED")
