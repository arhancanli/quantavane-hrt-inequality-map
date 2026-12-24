"""Section 13 (equal wedges of a disc), D = 4.  Floating point; no part of a proof.
Usage: equal_wedges.py [n]     n = layers of the mesh towards edges and corners (default 14)

1. The Killing field of step 6: the decomposition along the edge, and the inequality that makes it point into the wedge, at random
   points and slices.  Control: a slice with slope 0.97 > cos(pi/10) must break the inequality.
2. The static value G'(pi) from the exact surface of the half disc (a cone over a right angle), by quadrature.
3. Extremal surfaces of the wedges |phi| < theta/2 on the slice t = T(r), T = 0 and T = (1 - sqrt(1 - 4 c^2 r (1-r)))/(2c), c = 0.9
   (T(0) = T(1) = 0, |T'| <= 0.9): X = (d + e^u sin(psi) cos(p), e^u sin(psi) sin(p), e^u cos(psi)), t = e^u w, unknown u, w on the
   half sphere, quadratic elements, Newton's method.  From them, with s = pi/m,
   E(s) = area(M_+) - area(M_-) - (s/pi) area(H) = integral of E',  E'(s) = 2 + G'(pi+s) + G'(pi-s),
   where G'(theta) + 1/eps is the flux of the rotation through the mirror curve, and Q = m E.  The theorem: Q >= area(R) - area(H) > 0.
   Also phi_- <= min(phi_+ - s, pi - phi_+) at the nodes.  Control: the same test with the bound lowered by 0.02 must fail.
The values are compared with those of a second program that is not in this repository (other coordinates, elements of order 4), see REFERENCE."""
import sys, time
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
from scipy.integrate import quad
from scipy.optimize import brentq

OK = True
def check(name, good, text=""):
    global OK
    OK = OK and bool(good); print(("ok      " if good else "FAILED  ") + name + ("  " + text if text else ""), flush=True)

# (slope, m): E(pi/m) by the second program: T = 0 by differences of areas and by fluxes, c = 0.9 by fluxes on two meshes and two curves
REFERENCE = {(0.0, 5): (0.33333, 0.33344), (0.0, 9): (0.18437, 0.18444), (0.9, 5): (0.35396, 0.35374)}

def slice_(c):
    """T and T' for the profile with largest slope c"""
    if c == 0: return (lambda r: 0 * r), (lambda r: 0 * r)
    q = lambda r: np.sqrt(1 - 4 * c * c * r * (1 - r))
    return (lambda r: (1 - q(r)) / (2 * c)), (lambda r: c * (1 - 2 * r) / q(r))

# ---------------------------------------------------------------- 1. the field Z on the edge
def field(a, r, T, T1):
    """V = (1+X^2)/2 d_x - x X.d on the edge phi = a, minus its multiple of the tangent (d_r + T' d_t): inward normal part, time part, rest"""
    X = np.array([r * np.cos(a), r * np.sin(a), T]); X2 = r * r - T * T
    V = 0.5 * (1 + X2) * np.array([1.0, 0, 0]) - X[0] * X
    er, ea = np.array([np.cos(a), np.sin(a), 0]), np.array([-np.sin(a), np.cos(a), 0])
    W = V - (V @ er) * (er + np.array([0, 0, T1])); return -(W @ ea), W[2], abs(W @ er)
def part1():
    rng = np.random.default_rng(1); worst = 0; least = 9
    for _ in range(4000):
        m = rng.choice([3, 5, 7, 9, 11]); s = np.pi / m; kap = rng.uniform(0, 1) * np.cos(s / 2); th = np.pi + s * rng.uniform(-1, 1); a = th / 2
        r = rng.uniform(0, 1); T = kap * min(r, 1 - r) * rng.uniform(-1, 1); T1 = kap * rng.uniform(-1, 1)
        n, tau, rest = field(a, r, T, T1)
        n0, t0 = 0.5 * np.sin(a) * (1 + r * r - T * T), -0.5 * np.cos(a) * (2 * r * T + T1 * (1 - r * r - T * T))
        worst = max(worst, abs(n - n0), abs(tau - t0), rest); least = min(least, (n * n * (1 - T1 * T1) - tau * tau) / n ** 2)
    check("field Z: decomposition along the edge, 4000 random cases", worst < 1e-12, "largest error %.1e" % worst)
    check("field Z: moved edge spacelike to the edge", least > 0, "least value %.2e of 1 - T'^2 - tau^2/n^2" % least)
    bad = []
    for c in (0.9, 0.97):
        T, T1 = slice_(c); v = []
        for r in np.linspace(0, 1, 401):
            n, tau, _ = field((np.pi - np.pi / 5) / 2, r, T(r), T1(r)); v.append(n * n * (1 - T1(r) ** 2) - tau * tau)
        bad.append(min(v))
    check("field Z: slope 0.90 at m = 5 allowed", bad[0] > 0, "least value %.4f" % bad[0])
    check("control: slope 0.97 at m = 5 breaks the inequality", bad[1] < 0, "least value %.4f" % bad[1])

# ---------------------------------------------------------------- 2. exact static value at the angle pi
def exact():
    """half disc = right angle up to a conformal map; surface z = rho h(phi), (1+h^2)/(h^2 sqrt(1+h^2+h'^2)) = K"""
    top = lambda K: np.sqrt((1 + np.sqrt(1 + 4 * K * K)) / (2 * K * K))          # largest h: 1 + h^2 = K^2 h^4
    def phi(h, K):
        h0 = top(K)                                                              # h = h0 sin(w) removes the root at the top
        f = lambda w: K * (h0 * np.sin(w)) ** 2 * h0 * np.cos(w) / np.sqrt((1 + (h0 * np.sin(w)) ** 2) * (1 + (h0 * np.sin(w)) ** 2 - K * K * (h0 * np.sin(w)) ** 4))
        return quad(f, 0, np.arcsin(min(1.0, h / h0)), epsabs=1e-13, epsrel=1e-12)[0]
    K = brentq(lambda K: phi(top(K) * (1 - 1e-15), K) - np.pi / 4, 0.1, 10, xtol=1e-13); h0 = top(K)
    def g(w):
        h = h0 * np.sin(w); p = phi(h, K); return ((np.cos(p) + np.sin(p)) / np.sqrt(1 + h * h - K * K * h ** 4) - 1) / h ** 2 * h0 * np.cos(w)
    return 1e-4 * g(1e-4) + quad(g, 1e-4, np.pi / 2 - 1e-9, epsabs=1e-9, epsrel=1e-9, limit=200)[0] - 1 / h0

# ---------------------------------------------------------------- 3. extremal surfaces
def graded(a, b, n, q):  return a + (b - a) * np.concatenate([[0], q ** np.arange(n - 1, -1, -1.0)])      # layers towards a
def shape(x): return np.array([(1 - x) * (1 - 2 * x), 4 * x * (1 - x), x * (2 * x - 1)])
def dshape(x): return np.array([4 * x - 3, 4 - 8 * x, 4 * x - 1])
class Wedge:
    def __init__(self, theta, c=0.0, n=14, q=0.6, d=0.5):
        h = theta / 2; pc = np.arctan2(np.sin(h), np.cos(h) - d); self.theta, self.d = theta, d
        half = (pc + np.pi) / 2
        pe = np.concatenate([graded(pc, 0, n, q)[::-1], graded(pc, half, n, q)[1:], graded(np.pi, half, n, q)[::-1][1:]])
        ve = graded(0, 1, n + 2, q); se = np.arccos(ve)[::-1]; se = np.unique(np.concatenate([np.linspace(0, se[1], 4), se]))
        self.se, self.pe = se, pe
        S = np.sort(np.concatenate([se, (se[1:] + se[:-1]) / 2])); P = np.sort(np.concatenate([pe, (pe[1:] + pe[:-1]) / 2])); self.S, self.P = S, P
        N, M = len(S), len(P); idx = np.arange(N * M).reshape(N, M); idx[0] = 0; ns, npp = len(se) - 1, len(pe) - 1; self.N, self.M = N, M
        g, w = np.polynomial.legendre.leggauss(4); g, w = (g + 1) / 2, w / 2; L, D = shape(g), dshape(g)
        I, J = [q_.ravel() for q_ in np.meshgrid(np.arange(ns), np.arange(npp), indexing="ij")]; hs, hp = np.diff(se)[I], np.diff(pe)[J]
        el = np.array([idx[2 * I + a, 2 * J + b] for a in range(3) for b in range(3)]).T
        psi = se[I][:, None] + hs[:, None] * np.repeat(g, 4)[None]; W = np.outer(w, w).ravel()[None] * (hs * hp)[:, None] * np.sin(psi) / np.cos(psi) ** 2
        val = np.array([np.outer(L[a], L[b]).ravel() for a in range(3) for b in range(3)])
        d1 = np.array([np.outer(D[a], L[b]).ravel() for a in range(3) for b in range(3)])[None] / hs[:, None, None]
        d2 = np.array([np.outer(L[a], D[b]).ravel() for a in range(3) for b in range(3)])[None] / hp[:, None, None] / np.sin(psi)[:, None, :]
        self.el, self.W, self.B = el, W, (np.broadcast_to(val, d2.shape), np.broadcast_to(d1, d2.shape), d2)
        arc = P <= pc + 1e-13; R = np.empty(M); r = np.ones(M)
        R[arc] = -d * np.cos(P[arc]) + np.sqrt(1 - (d * np.sin(P[arc])) ** 2); e = ~arc
        R[e] = d * np.sin(h) / np.sin(P[e] - h); r[e] = d * np.sin(P[e]) / np.sin(P[e] - h)
        free = np.zeros(N * M, bool); free[np.unique(el)] = True; free[idx[-1]] = False; self.free = np.where(free)[0]
        self.u = (np.log(R)[None] * np.sin(S)[:, None] ** 4).ravel(); self.u[idx[-1]] = np.log(R); self.w = np.zeros(N * M); self.u[idx[0]] = self.u[0]
        self.newton(static=True)
        for x0, x1 in ([] if c == 0 else [(0, 0.5), (0.5, 0.8), (0.8, 1)]):       # first guess t = T(distance from the centre), a spacelike graph
            e = np.exp(self.u); si = np.sin(S)[:, None]; l = np.sqrt((d + e.reshape(N, M) * si * np.cos(P)) ** 2 + (e.reshape(N, M) * si * np.sin(P)) ** 2 + (e.reshape(N, M) * np.cos(S)[:, None]) ** 2)
            l = np.clip(l, 0, 1); l[-1] = np.clip(r, 0, 1); self.w = self.w + ((slice_(c * x1)[0](l) - slice_(c * x0)[0](l) if x0 else slice_(c * x1)[0](l)).ravel()) / e
            self.w[idx[-1]] = slice_(c * x1)[0](l[-1]) / R; self.newton()
        self.u, self.w = self.u.reshape(N, M).copy(), self.w.reshape(N, M).copy(); self.u[0], self.w[0] = self.u[0, 0], self.w[0, 0]
    def density(self, u, w, second=True):
        """F = sqrt(D) with D = 1 + |a|^2 - |b + e a|^2 - (a x b)^2, a = grad u, e = w, b = grad w; first and second derivatives"""
        a1, a2 = (np.einsum("ea,eaq->eq", u[self.el], B) for B in self.B[1:]); e, b1, b2 = (np.einsum("ea,eaq->eq", w[self.el], B) for B in self.B)
        s1, s2, x = b1 + e * a1, b2 + e * a2, a1 * b2 - a2 * b1; D = 1 + a1 * a1 + a2 * a2 - s1 * s1 - s2 * s2 - x * x
        if not second or D.min() <= 0: return D, None, None
        z, o = 0 * a1, 1 + 0 * a1                                                # variables: a1, a2, e, b1, b2
        ds1, ds2, dx = np.stack([e, z, a1, o, z]), np.stack([z, e, a2, z, o]), np.stack([b2, -b1, z, -a2, a1])
        G = np.stack([2 * a1, 2 * a2, z, z, z]) - 2 * s1 * ds1 - 2 * s2 * ds2 - 2 * x * dx
        H = -2 * (ds1[:, None] * ds1[None] + ds2[:, None] * ds2[None] + dx[:, None] * dx[None])
        H[0, 0] += 2; H[1, 1] += 2
        for i, j, v in ((0, 2, -2 * s1), (1, 2, -2 * s2), (0, 4, -2 * x), (1, 3, 2 * x)): H[i, j] += v; H[j, i] += v
        F = np.sqrt(D); return D, G / (2 * F), H / (2 * F) - G[:, None] * G[None] / (4 * F ** 3)
    def newton(self, static=False):
        n = self.N * self.M; B0, B1, B2 = self.B; Z = np.zeros_like(B2)
        C = np.stack([np.concatenate(p, 1) for p in ((B1, Z), (B2, Z), (Z, B0), (Z, B1), (Z, B2))])            # variable, element, dof, point
        el = np.concatenate([self.el, self.el + n], 1); free = self.free if static else np.concatenate([self.free, self.free + n])
        for it in range(40):
            D, G, H = self.density(self.u, self.w); assert G is not None, "surface not spacelike"
            r = np.bincount(el.ravel(), np.einsum("ieq,ieaq->ea", self.W * G, C, optimize=True).ravel(), 2 * n)
            CH = np.einsum("ijeq,jeaq->ieaq", self.W * H, C, optimize=True); K = np.einsum("ieaq,iebq->eab", CH, C, optimize=True)
            A = sp.csr_matrix((K.ravel(), (np.repeat(el, 18, 1).ravel(), np.tile(el, (1, 18)).ravel())), shape=(2 * n, 2 * n))[free][:, free]
            dx = np.zeros(2 * n); dx[free] = -sl.spsolve(A.tocsc(), r[free]); size = abs(dx).max(); t = min(1.0, 0.5 / size) if size > 0 else 1.0
            while t > 1e-4:                                                      # halve until spacelike; in the static, convex case until the area falls
                D1 = self.density(self.u + t * dx[:n], self.w + t * dx[n:], False)[0]
                if D1.min() > 0 and (not static or (self.W * (np.sqrt(D1) - np.sqrt(D))).sum() < 1e-9): break
                t /= 2
            self.u = self.u + t * dx[:n]; self.w = self.w + t * dx[n:]
            if size < 1e-9: break
        assert size < 1e-9, "no convergence"
    def flux(self, eps):
        """integral of |xi| = r/z over the mirror curve cut at z = eps: the part phi = 0, and minus the part phi = pi"""
        g, wg = np.polynomial.legendre.leggauss(12); g, wg = (g + 1) / 2, wg / 2; out = [0.0, 0.0]
        for j, sign in ((0, 1), (self.M - 1, -1)):
            for e in range(len(self.se) - 1):
                h = self.se[e + 1] - self.se[e]; u, w = self.u[2 * e:2 * e + 3, j], self.w[2 * e:2 * e + 3, j]
                height = lambda x: np.exp(u @ shape(x)) * np.cos(self.se[e] + h * x) - eps
                if height(0.0) <= 0: continue
                top = 1.0 if height(1.0) >= 0 else brentq(height, 0, 1, xtol=1e-14)
                for k in range(6):
                    x = top * (k + g) / 6; psi = self.se[e] + h * x; U, U1, w0, w1 = u @ shape(x), u @ dshape(x) / h, w @ shape(x), w @ dshape(x) / h
                    v = (self.d + sign * np.exp(U) * np.sin(psi)) / (np.exp(U) * np.cos(psi)) * np.sqrt(1 + U1 ** 2 - (w1 + w0 * U1) ** 2) / np.cos(psi)
                    q = v * wg * top * h / 6; out[0] += q[v > 0].sum(); out[1] += q[v <= 0].sum()
        return out
    def slope(self, eps=0.004): return sum(self.flux(eps)) - 1 / eps
    def value(self, psi, p):
        """u at given angles"""
        i = np.clip(np.searchsorted(self.se, psi, "right") - 1, 0, len(self.se) - 2); j = np.clip(np.searchsorted(self.pe, p, "right") - 1, 0, len(self.pe) - 2)
        a, b = shape((psi - self.se[i]) / (self.se[i + 1] - self.se[i])), shape((p - self.pe[j]) / (self.pe[j + 1] - self.pe[j]))
        return sum(a[k] * b[l] * self.u[2 * i + k, 2 * j + l] for k in range(3) for l in range(3))
def margin(P, M, s, shift=0.0):
    """least radial distance of the surface phi = min(phi_+ - s, pi - phi_+) - shift, made from P = M_(pi+s), from M = M_(pi-s); z > 0.03"""
    rad = np.exp(P.u) * np.sin(P.S)[:, None]; x, y, z = P.d + rad * np.cos(P.P), rad * np.sin(P.P), np.exp(P.u) * np.cos(P.S)[:, None]
    r, phi = np.hypot(x, y), np.arctan2(y, x); chi = np.minimum(phi - s, np.pi - phi) - shift; k = (chi > 0.01) & (z > 0.03)
    X, Y, z = r[k] * np.cos(chi[k]) - M.d, r[k] * np.sin(chi[k]), z[k]; rho = np.sqrt(X * X + Y * Y + z * z)
    return (np.log(rho) - M.value(np.arccos(np.clip(z / rho, 0, 1)), np.arctan2(Y, X))).min(), int(k.sum())

def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 14; t0 = time.time(); part1()
    ex = exact(); half = Wedge(np.pi, n=n); eps = 0.01; g = half.slope(eps); print("static half disc: G'(pi) = %.5f from the exact surface, %.5f from elements (cut at %g)" % (ex, g, eps))
    check("static G'(pi), elements against the exact surface", abs(g - ex) < 6e-4, "difference %.1e" % (g - ex))
    x, w = np.polynomial.legendre.leggauss(3)
    print("%8s %3s %9s %9s %9s %9s %11s" % ("slope", "m", "E'(0+)", "E'(s)", "E(s)", "Q = m E", "bound for Q"))
    for c, m in ((0.0, 5), (0.0, 9), (0.9, 5)):
        s = np.pi / m; nodes = s * (x + 1) / 2; E1 = [2 + Wedge(np.pi + a, c, n).slope() + Wedge(np.pi - a, c, n).slope() for a in nodes]
        E = s / 2 * (w @ E1); P, M = Wedge(np.pi + s, c, n), Wedge(np.pi - s, c, n); Es = 2 + P.slope() + M.slope(); bound = 2 * np.pi * (1 + P.flux(0.004)[0] - 1 / 0.004)
        print("%8.2f %3d %9.4f %9.4f %9.5f %9.4f %11.4f     (%.0f s)" % (c, m, E1[0], Es, E, m * E, bound, time.time() - t0), flush=True)
        check("slope %.2f, m = %d: Q >= area(R) - area(H) > 0" % (c, m), m * E > bound > 0)
        a, k = margin(P, M, s); b, _ = margin(P, M, s, 0.02)
        check("slope %.2f, m = %d: phi_- <= min(phi_+ - s, pi - phi_+)" % (c, m), a > -1e-3, "least distance %.1e at %d nodes" % (a, k))
        check("control: the bound lowered by 0.02 is broken", b < -3e-3, "least distance %.1e" % b)
        if (c, m) in REFERENCE:
            v = REFERENCE[c, m]; check("slope %.2f, m = %d: E(s) against the second program" % (c, m), max(abs(E - q) for q in v) < 1e-3, "%.5f against %s" % (E, ", ".join("%.5f" % q for q in v)))
    print("RESULT " + ("ALL CHECKS PASSED" if OK else "SOMETHING IS WRONG")); return 0 if OK else 1
if __name__ == "__main__": sys.exit(main())
