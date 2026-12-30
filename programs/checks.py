#!/usr/bin/env python3
"""Numbers for Section 8 of the paper. Floating-point arithmetic without error bounds; the proofs do not use this program.
Massless scalar field on the Kerr metric, units M = 1, 0 <= a < 1.
 1. Horizon coordinates of Section 6 (symbolic), with a control: a wrong angular velocity of the horizon.
 2. Energy and angular momentum per time, L_E and L_J, of Unruh's state: partial sums in l, reflection coefficients with two methods,
    comparison with the table of Taylor, Chambers and Hiscock (1998); positivity of the occupation numbers.
 3. The reflection coefficient at a finite sphere r = rho tends to the one at infinity.
Controls that must fail: wrong thermal factor in the superradiant range, wrong angular eigenvalue, wrong temperature.
"""
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

bad = []


def check(name, ok, info=""):
    print(("ok       " if ok else "FAILED   ") + name + ("  " + info if info else ""), flush=True)
    if not ok:
        bad.append(name)


def control(name, passes, info=""):
    """passes = True means that the wrong version satisfies the test: then the test is worthless."""
    print(("FAILED   " if passes else "control  ") + name + (": passes, it should not" if passes else ": does not pass, as it must") + "  " + info, flush=True)
    if passes:
        bad.append(name)


# ---------------------------------------------------------------- 1. horizon coordinates
def horizon(factor):
    """U = -(r-r_+) exp(-kappa v), psi = phi_+ - Om v on the ingoing form of the metric; Om is multiplied by factor.
    Returns the quantities that must vanish on the horizon."""
    v, r, th, rp, rm = sp.symbols("v r theta r_p r_m", positive=True)
    a2 = rp * rm                                  # M = 1 means r_p + r_m = 2; kept general: 2M = r_p + r_m
    a = sp.sqrt(a2)
    s2 = sp.sin(th) ** 2
    p = r ** 2 + a2
    pp = p.subs(r, rp)
    D = (r - rp) * (r - rm)
    kap = (rp - rm) / (2 * pp)
    Om = factor * a / pp
    y = r - rp
    e = sp.exp(-kap * v)
    # Sigma * inverse metric in (v, r, phi_+)
    G = sp.Matrix([[a2 * s2, p, a], [p, D, a], [a, a, 1 / s2]])
    dU = sp.Matrix([kap * y * e, -e, 0])
    dpsi = sp.Matrix([-Om, 0, 1])
    dv = sp.Matrix([1, 0, 0])
    gUU = sp.simplify((dU.T * G * dU)[0])
    gUp = sp.simplify((dU.T * G * dpsi)[0])
    gUv = sp.simplify((dU.T * G * dv)[0])
    # box U = (1/sin) [ d_v (sin g^{vU}) + d_r (sin g^{rU}) ] / Sigma in the coordinates (v, r, theta, phi_+)
    J = G * dU
    boxU = sp.simplify(sp.diff(J[0], v) + sp.diff(J[1], r))
    at = lambda f: sp.simplify(f.subs(r, rp))
    # g^{UU} must vanish to second order, the others to first order
    return [at(gUU), at(sp.diff(gUU, r)), at(gUp), at(boxU), sp.simplify(at(gUv) + pp * e)]


print("1. Horizon coordinates (symbolic)")
res = horizon(1)
check("g^UU = O(U^2), g^(U psi) = O(U), box U = O(U), g^(Uv) = -p(r_+) exp(-kappa v)/Sigma on the horizon", all(x == 0 for x in res))
res = horizon(sp.Rational(9, 10))
control("angular velocity of the horizon times 0.9", all(x == 0 for x in res), "g^(U psi) Sigma = " + str(res[2])[:60])


# ---------------------------------------------------------------- 2. luminosities
def spheroidal(m, l, c):
    """l-th eigenvalue of -(1/s)(s S')' + (m/s - c s)^2 S, s = sin(theta), in the basis of associated Legendre functions."""
    am = abs(m)
    n = l - am + 14
    j = am + np.arange(n)
    off = np.sqrt(((j + 1.0) ** 2 - m * m) / ((2 * j + 1.0) * (2 * j + 3.0)))
    X = np.diag(off[:-1], 1) + np.diag(off[:-1], -1)
    H = np.diag(j * (j + 1.0)) + (c * c - 2 * m * c) * np.eye(n) - c * c * (X @ X)
    return np.linalg.eigvalsh(H)[l - am]


def data(a):
    rp = 1 + np.sqrt(1 - a * a)
    rm = 2 - rp
    q = rp * rp + a * a
    return rp, rm, q, a / q, (rp - rm) / (2 * q)      # r_+, r_-, p(r_+), Omega, kappa


def series(om, m, lam, a, sig, r, terms=30):
    """Solution exp(i sig om x) r^(-1) (1 + c_1/r + ...) at the radius r, without the exponential; vectors in om, lam.
    Returns u and p u_x + i sig om p u. The asymptotic series is cut at its smallest term."""
    D = np.array([a * a, -2.0, 1.0])
    p = np.array([a * a, 0.0, 1.0])
    A = np.convolve(D, D)
    B0 = np.convolve(D, [-2.0, 2.0])
    B1 = 2 * np.convolve(p, D)
    n = len(om)
    c = np.zeros((terms, n), complex)
    c[0] = 1
    rest = np.zeros((terms + 8, n), complex)          # rest[s]: coefficient of r^(3-s)
    iso = 1j * sig * om

    def add(j):
        s = j + 1.0                                   # u contains c_j r^(-s)
        cj = c[j]
        for i in range(5):
            for deg, val in ((i - s - 2, A[i] * s * (s + 1) + 0 * iso), (i - s - 1, -s * iso * B1[i])):
                t = int(round(3 - deg - 1))
                if 0 <= t < rest.shape[0]:
                    rest[t] += cj * val
        for i in range(4):
            t = int(round(3 - (i - s - 1) - 1))
            if 0 <= t < rest.shape[0]:
                rest[t] += -s * B0[i] * cj
        cc = [iso * 0 + a * a * m * m - 2 * a * m * om * a * a - lam * a * a, 2 * iso * a * a + 2 * lam, -4 * iso - 2 * a * m * om - lam, 2 * iso]
        for i in range(4):
            t = int(round(3 - (i - s) - 1))
            if 0 <= t < rest.shape[0]:
                rest[t] += cj * cc[i]

    add(0)
    for j in range(1, terms):
        c[j] = rest[j] / (2 * iso * j)                # leading coefficient of c_j r^(-j-1): 2 i sig om (1 - (j+1))
        add(j)
    size = np.abs(c) * r ** (-np.arange(terms)[:, None] * 1.0)
    cut = np.maximum(3, np.argmin(size, axis=0))
    c = c * (np.arange(terms)[:, None] < cut)
    pw = r ** (-(np.arange(terms)[:, None] + 1.0))
    u = np.sum(c * pw, axis=0)
    du = np.sum(-(np.arange(terms)[:, None] + 1.0) * c * pw, axis=0) / r
    Dr = r * r - 2 * r + a * a
    return u, Dr * du + iso * (r * r + a * a) * u


def up_modes(a, m, l, om, r_end, eig=None):
    """Solutions p(r_+)^(1/2) R exp(-i k x) -> 1 at the horizon, up to a constant phase. Returns k, R, p R_x at r_end and lam."""
    rp, rm, q, Om, kap = data(a)
    k = om - m * Om
    lam = np.array([spheroidal(m, l, a * w) for w in om]) if eig is None else np.full(len(om), float(eig))
    e0 = 1e-8
    n = len(om)
    # R = (r-r_+)^nu (1 + b (r-r_+)), nu = i k/(2 kappa), b from the radial equation
    nu = 1j * k / (2 * kap)
    d = rp - rm
    K0 = q * k
    b = -(2 * d * nu * nu + d * nu + 4 * rp * om * K0 - lam * d) / (d * d * (2 * nu + 1))
    R0 = (1 + b * e0) / np.sqrt(q)
    S0 = (d + e0) * (nu + b * (nu + 1) * e0) / np.sqrt(q)

    def f(y, Y):
        z = np.exp(y)
        r = rp + z
        K = (r * r + a * a) * om - a * m
        return np.concatenate([Y[n:] / (r - rm), -(K * K / (r - rm) - lam * z) * Y[:n]])

    ends = np.atleast_1d(np.array(r_end, float))
    s = solve_ivp(f, (np.log(e0), np.log(ends[-1] - rp)), np.concatenate([R0, S0]), method="DOP853", rtol=1e-10, atol=1e-13,
                  t_eval=np.log(ends - rp))
    return k, s.y[:n], s.y[n:], lam


def transmission(a, m, l, om, eig=None, r0=70.0):
    """1 - |R|^2 with two methods: from the amplitude of the outgoing part, and from the ratio of the two amplitudes."""
    k, R, S, lam = up_modes(a, m, l, om, [r0], eig)
    R, S = R[:, 0], S[:, 0]
    u1, w1 = series(om, m, lam, a, 1, r0)
    u2, w2 = series(om, m, lam, a, -1, r0)
    det = u1 * w2 - u2 * w1
    al = (R * w2 - u2 * S) / det
    be = (u1 * S - R * w1) / det
    return k, k / (om * np.abs(al) ** 2), 1 - np.abs(be / al) ** 2


xg, wg = np.polynomial.legendre.leggauss(14)


def intervals(a, m, T):
    _, _, _, Om, _ = data(a)
    edge = m * Om
    if edge > 0:
        return [(0.03 * edge, 0.4 * edge), (0.4 * edge, edge), (edge, edge + 5 * T), (edge + 5 * T, edge + 18 * T)]
    return [(0.02 * T, 0.6 * T), (0.6 * T, 5 * T), (5 * T, 18 * T)]


def luminosity(a, lmax, wrong=None):
    """Partial sums of L_E and L_J up to l = lmax. wrong: 'thermal', 'eigenvalue', 'temperature' for the controls."""
    rp, rm, q, Om, kap = data(a)
    T = kap / (2 * np.pi)
    Tused = 1 / (8 * np.pi) if wrong == "temperature" else T
    LE = LJ = 0.0
    out = []
    dif = 0.0
    sup = 0.0
    low = np.inf
    for l in range(lmax + 1):
        for m in range(-l, l + 1):
            for lo, hi in intervals(a, m, T):
                om = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
                w = 0.5 * (hi - lo) * wg
                k, G1, G2 = transmission(a, m, l, om, l * (l + 1) if wrong == "eigenvalue" else None)
                kk = np.abs(k) if wrong == "thermal" else k
                N = G1 / np.expm1(kk / Tused)
                LE += np.sum(w * om * N) / (2 * np.pi)
                LJ += np.sum(w * m * N) / (2 * np.pi)
                dif = max(dif, np.max(np.abs(G1 - G2) * np.minimum(1, om / 0.02)))
                sup = max(sup, np.max(-G1))
                low = min(low, N.min())
        out.append((LE, LJ))
    return out, Om, dif, sup, low


# Taylor, Chambers, Hiscock, Phys. Rev. D 58 (1998) 044012, arXiv:gr-qc/9801044, Table I: f = L_E and g = L_J/a for one scalar field
TABLE = {0.01: (7.429e-5, 8.867e-5), 0.5: (6.996e-5, 1.281e-4), 0.9: (1.024e-4, 3.166e-4), 0.99: (2.283e-4, 6.160e-4)}
LMAX = {0.01: 3, 0.5: 5, 0.9: 7, 0.99: 10}
print("2. Energy and angular momentum per time in Unruh's state (hbar = c = G = M = 1)")
values = {}
for a in (0.01, 0.5, 0.9, 0.99):
    sums, Om, dif, sup, low = luminosity(a, LMAX[a])
    E = [s[0] for s in sums]
    J = [s[1] for s in sums]
    values[a] = (E[-1], J[-1], E[-1] - Om * J[-1])
    print("  a = %.2f  L_E up to l = 0, 1, ...: " % a + " ".join("%.4e" % x for x in E))
    print("            L_J up to l = 0, 1, ...: " + " ".join("%.4e" % x for x in J))
    print("            heat L_E - Om L_J = %+.3e   largest |R|^2 - 1 = %.2e" % (values[a][2], sup))
    inc = np.diff(E)
    ratio = inc[-1] / inc[-2]
    tail = inc[-1] * ratio / (1 - ratio)
    check("a = %.2f: increments in l decrease, estimated rest below 0.3 per cent" % a, bool(np.all(inc[1:] < inc[:-1] * (1.6 if a > 0.95 else 1)) and 0 < tail < 3e-3 * E[-1]),
          "last ratio %.2f, estimated rest %.1e" % (ratio, tail))
    check("a = %.2f: two methods for 1 - |R|^2" % a, dif < 1e-4, "largest difference %.1e" % dif)
    check("a = %.2f: every occupation number is positive, also for 0 < om < m Om" % a, low > 0, "smallest %.1e" % low)
    f, g = TABLE[a]
    check("a = %.2f: table of 1998 within 2 per cent" % a, abs(E[-1] / f - 1) < 0.02 and abs(J[-1] / a / g - 1) < 0.02,
          "L_E/table = %.4f, L_J/table = %.4f" % (E[-1] / f, J[-1] / a / g))
check("heat positive at a = 0.9 and negative at a = 0.99 (known, 1998)", values[0.9][2] > 0 > values[0.99][2])
for w, name in (("thermal", "thermal factor with |k| in place of k"), ("eigenvalue", "angular eigenvalue l(l+1) in place of the spheroidal one"),
                ("temperature", "temperature of the hole without rotation")):
    s = luminosity(0.9, 4, w)[0][-1]
    f, g = TABLE[0.9]
    control(name + ", a = 0.9", abs(s[0] / f - 1) < 0.02 and abs(s[1] / 0.9 / g - 1) < 0.02, "L_E/table = %.3f, L_J/table = %.3f" % (s[0] / f, s[1] / 0.9 / g))

# ---------------------------------------------------------------- 3. finite sphere
print("3. Reflection coefficient at the sphere r = rho")
rhos = [50.0, 200.0, 800.0, 3200.0]
for a, m, l, w in ((0.9, 1, 1, 0.2), (0.9, 1, 1, 0.4), (0.9, -1, 1, 0.2), (0.99, 2, 2, 0.7), (0.5, 0, 0, 0.1)):
    om = np.array([w])
    k, R, S, lam = up_modes(a, m, l, om, rhos)
    p = np.array(rhos) ** 2 + a * a
    Rx = S[0] / p
    o = 0.5 * (-1j * w * R[0] - Rx)
    i = 0.5 * (-1j * w * R[0] + Rx)
    G = 1 - np.abs(i / o) ** 2
    ident = np.max(np.abs(G - w * k[0] / (p * np.abs(o) ** 2)))
    Ginf = transmission(a, m, l, om)[1][0]
    print("  a = %.2f m = %+d l = %d om = %.2f k = %+.3f: " % (a, m, l, w, k[0]) + " ".join("%+.4e" % x for x in G) + "  infinity %+.4e" % Ginf)
    check("   om k = p (|o|^2 - |i|^2), and the limit rho -> infinity", ident < 1e-8 and abs(G[-1] / Ginf - 1) < 0.02 and np.sign(G[-1]) == np.sign(k[0]), "identity %.0e" % ident)

print("RESULT ALL CHECKS PASSED" if not bad else "RESULT NOT PASSED: " + "; ".join(bad))
raise SystemExit(1 if bad else 0)
