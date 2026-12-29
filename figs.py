# Data and TikZ code for the figures of main.tex (standard library only).
# usage: figs.py [segment forest weight sequence errors regular gain steps two shape threshold ratio lu orders maxima convert tabseq]
# The last five read the logs of the checking programs and need no search.
import math, os, random, re, sys

from all_orders import hop

os.makedirs("figs", exist_ok=True)
random.seed(7)


class Plot:
    def __init__(s, x0, x1, y0, y1, w=9.0, h=5.0):
        s.b = (x0, x1, y0, y1, w, h); s.o = ["\\begin{tikzpicture}[font=\\small]"]
        s.o.append("\\draw (0,0) rectangle (%.2f,%.2f);" % (w, h))

    def xy(s, x, y):
        x0, x1, y0, y1, w, h = s.b
        return "(%.3f,%.3f)" % ((x - x0) / (x1 - x0) * w, (y - y0) / (y1 - y0) * h)

    def ticks(s, xs, ys, xl, yl):
        w, h = s.b[4:]
        for x, t in xs: s.o.append("\\draw %s -- +(0,0.1); \\node[below] at %s {%s};" % (s.xy(x, s.b[2]), s.xy(x, s.b[2]), t))
        for y, t in ys: s.o.append("\\draw %s -- +(0.1,0); \\node[left] at %s {%s};" % (s.xy(s.b[0], y), s.xy(s.b[0], y), t))
        s.o.append("\\node[below] at (%.2f,-0.5) {%s};" % (w / 2, xl)); s.o.append("\\node[rotate=90] at (-1.25,%.2f) {%s};" % (h / 2, yl))

    def line(s, pts, st="thick"): s.o.append("\\draw[%s] %s;" % (st, " -- ".join(s.xy(*p) for p in pts)))

    def marks(s, pts, m):
        for p in pts:
            c = s.xy(*p)
            s.o.append({"o": "\\draw[fill=white] %s circle (0.07);", "s": "\\fill %s ++(-0.07,-0.07) rectangle +(0.14,0.14);",
                        "t": "\\draw[fill=gray!50] %s ++(-0.09,-0.06) -- ++(0.18,0) -- ++(-0.09,0.15) -- cycle;", "d": "\\fill %s circle (0.05);"}[m] % c)

    def save(s, name): open("figs/" + name, "w").write("\n".join(s.o + ["\\end{tikzpicture}"]) + "\n")


def top(p, mu, n):
    return sorted(((x * m, i, j) for j, m in enumerate(mu) for i, x in enumerate(p)), key=lambda z: (-z[0], z[1], z[2]))[:n]


def over(p, mu): return sum(math.sqrt(x * q[0]) for x, q in zip(p, top(p, mu, len(p))))


def fc(p, mu):
    bl = []
    for x, (q, _, _) in zip(p, top(p, mu, len(p))):
        P, Q = x, q
        while bl and bl[-1][1] * P >= Q * bl[-1][0]:
            a, b = bl.pop(); P += a; Q += b
        bl.append((P, Q))
    return sum(math.sqrt(P * Q) for P, Q in bl)


def best(mu, n, starts, steps, v0=None):
    F, arg = 0, None
    for k in range(starts):
        v = [(i + 1) ** -0.5 * (1 + 0.5 * random.random()) if k else (i + 1) ** -0.5 for i in range(n)]
        if v0: v = v0[:]
        for _ in range(steps):
            v.sort(reverse=True); w = v[:]
            for r, (_, i, j) in enumerate(top([x * x for x in v], mu, n)):
                c = math.sqrt(mu[j]); w[r] += c * v[i]; w[i] += c * v[r]
            z = math.sqrt(sum(x * x for x in w)); v = [x / z for x in w]
        p = sorted((x * x for x in v), reverse=True); f = over(p, mu)
        if f > F: F, arg = f, p
    return F, arg


def search(mu, n, starts, short, long):  # many short runs from random states, then polish the best few
    runs = []
    for _ in range(starts):
        v = [math.exp(-3 * random.random() * math.log(i + 1) * 0.3 + 0.6 * random.gauss(0, 1)) for i in range(n)]
        runs.append(best(mu, n, 1, short, v))
    runs.sort(key=lambda z: -z[0])
    return max((best(mu, n, 1, long, [math.sqrt(x) for x in p]) for _, p in runs[:4]), key=lambda z: z[0])


def exact(K, m=2):  # best F for n = m^K, flat target
    b = m ** -0.5; g = lambda t: 2 * (math.cos(t) - b) * math.sin((K + 1) * t) - (1 - b * b) * math.sin(K * t)
    lo = 1e-9; st = math.pi / (400 * (K + 1)); hi = lo + st
    while g(hi) > 0: lo = hi; hi += st
    for _ in range(80):
        mid = (lo + hi) / 2
        if g(mid) > 0: lo = mid
        else: hi = mid
    return math.cos(lo)


def merged(a, mu):  # sum sqrt(p_r q_r) for decreasing a (squared, unnormalised)
    n = len(a); ptr = [0] * len(mu); s = 0.0; R = range(len(mu))
    for x in a:
        k = max(R, key=lambda j: mu[j] * a[ptr[j]] if ptr[j] < n else -1); s += math.sqrt(x * mu[k] * a[ptr[k]]); ptr[k] += 1
    return s / sum(a)


def seq2(i):  # f(i)^2
    u = int(bin(i)[2:][::-1], 2) / 2 ** i.bit_length(); X = -math.log(u)
    return math.sin(math.pi * (X + 2) / (math.log(i) + 4)) ** 2 / u


B = (0.5, 0.5); M = (0.8, 0.2); ent = lambda mu: -sum(x * math.log(x) for x in mu)

want = lambda x: len(sys.argv) < 2 or x in sys.argv[1:]

if want("segment"):
    F, ps = best(B, 3, 5, 1500); p0 = (0.8, 0.1, 0.1); print("n=3 best %.7f p" % F, ["%.4f" % x for x in ps], "p0: F %.4f Fc %.4f" % (over(p0, B), fc(p0, B)))
    S = [k / 100 for k in range(-100, 141, 4)]; P = [(s, sorted(((1 - s) * a + s * b for a, b in zip(ps, p0)), reverse=True)) for s in S]; P = [(s, p) for s, p in P if p[-1] > 0]
    print("segment s from %.2f to %.2f, max Fc-F %.4f" % (P[0][0], P[-1][0], max(fc(p, B) - over(p, B) for _, p in P)))
    g = Plot(-0.5, 1.5, 0.80, 0.88); g.ticks([(x, "$%g$" % x) for x in (-0.5, 0, 0.5, 1, 1.5)], [(y, "$%.2f$" % y) for y in (0.80, 0.82, 0.84, 0.86, 0.88)], "$s$", "overlap")
    ok = [(s, p) for s, p in P if over(p, B) > 0.80]
    g.line([(s, over(p, B)) for s, p in ok]); g.line([(s, fc(p, B)) for s, p in ok], "thick,dashed"); g.save("segment.tex")

if want("forest"):
    F, v = hop(M, 12, 300); p = [x * x for x in v]; print("n=12 best %.6f" % F); o = ["\\begin{tikzpicture}[font=\\small,>=stealth]"]
    for r in range(1, 13): o.append("\\node[circle,draw,inner sep=1.5pt,minimum size=5.5mm] (a%d) at (%.2f,0) {%d};" % (r, (r - 1) * 1.05, r))
    for r, (_, i, j) in enumerate(top(p, M, 12), 1):
        i += 1; st = "->" + (",dashed" if j else ""); side = "below" if j else "above"
        if i == r: o.append("\\draw[%s] (a%d) to[loop %s] (a%d);" % (st, r, side, r))
        else: o.append("\\draw[%s] (a%d) to[bend %s=45] (a%d);" % (st, r, "left" if j else "right", i))
    open("figs/forest.tex", "w").write("\n".join(o + ["\\end{tikzpicture}"]) + "\n")
    print("pairs", [(r, i + 1, j + 1) for r, (_, i, j) in enumerate(top(p, M, 12), 1)])

if want("weight"):
    F, v = hop(M, 64, 250, 200); p = [x * x for x in v]; t = [math.sqrt(q[0] / x) for x, q in zip(p, top(p, M, 64))]
    print("n=64 best %.6f increasing %s t1 %.6f tn %.4f" % (F, all(b > a - 1e-6 for a, b in zip(t, t[1:])), t[0], t[-1]))
    hi = math.ceil(max(t) * 10) / 10; g = Plot(0, math.log(64), 0.85, hi)
    g.ticks([(math.log(x), "$%d$" % x) for x in (1, 2, 4, 8, 16, 32, 64)], [(0.9, "$0.9$"), (1, "$1$")] + [(1 + 0.1 * k, "$%.1f$" % (1 + 0.1 * k)) for k in range(1, int((hi - 1) * 10 + 0.5) + 1)], "$r$", "$t_r$")
    g.marks([(math.log(r), x) for r, x in enumerate(t, 1)], "d"); g.save("weight.tex")

if want("sequence"):
    v = [(i, math.log10(seq2(i))) for i in range(1, 65)]; lo = math.floor(min(y for _, y in v)); hi = math.ceil(max(y for _, y in v))
    print("sequence log10 range", lo, hi); g = Plot(0, 65, lo, hi, 11, 4.5)
    g.ticks([(x, "$%d$" % x) for x in (1, 8, 16, 24, 32, 40, 48, 56, 64)], [(y, "$10^{%d}$" % y) for y in range(lo, hi + 1)], "$i$", "$f(i)^2$"); g.marks(v, "d"); g.save("sequence.tex")

if want("errors"):
    Ks = range(3, 17); e1 = [(K, 1 - exact(K)) for K in range(1, 17)]
    print("exact", ["%.4f" % (1 - y) for _, y in e1[:4]], flush=True)
    h = [1 / i for i in range(1, 2 ** 16 + 1)]; f2 = [seq2(i) for i in range(1, 2 ** 16 + 1)]
    e2 = [(K, 1 - merged(sorted(f2[:2 ** K], reverse=True), B)) for K in Ks]; e3 = [(K, 1 - merged(h[:2 ** K], B)) for K in Ks]
    print("seq 2^9 %.5f 2^15 %.5f; 1/i 2^16 %.5f" % (e2[6][1], e2[12][1], e3[-1][1]), flush=True)
    g = Plot(0.5, 16.5, -2.2, -0.4); L = lambda q: [(x, math.log10(y)) for x, y in q]
    g.ticks([(x, "$2^{%d}$" % x) for x in (1, 4, 7, 10, 13, 16)], [(math.log10(y), "$%g$" % y) for y in (0.01, 0.02, 0.05, 0.1, 0.2)], "$n$", "$1-F$")
    c = math.pi ** 2 * ent(B) ** 2 / 2; g.line(L([(K, c / (K * math.log(2)) ** 2) for K in range(4, 17)]), "dashed")
    g.marks(L(e3), "t"); g.marks(L(e2), "s"); g.marks(L(e1), "o"); g.save("errors.tex")

if want("regular"):
    fam = [lambda i: 1 / i, lambda i: math.log(math.log(i) + 3) / i, lambda i: 1 / (i * math.log(i + math.e) ** 0.3)]; g = Plot(3.5, 16.5, 0.16, 0.34)
    g.ticks([(x, "$2^{%d}$" % x) for x in (4, 6, 8, 10, 12, 14, 16)], [(y, "$%.2f$" % y) for y in (0.16, 0.20, 0.24, 0.28, 0.32)], "$n$", "$(1-F)\\ln n$"); g.line([(3.5, ent(M) / 2), (16.5, ent(M) / 2)], "dashed")
    for q, m in zip(fam, "ost"):
        a = [q(i) for i in range(1, 2 ** 16 + 1)]; pts = [(K, (1 - merged(a[:2 ** K], M)) * K * math.log(2)) for K in range(4, 17)]
        print(m, "decreasing", all(x >= y for x, y in zip(a, a[1:])), "%.4f ... %.4f" % (pts[0][1], pts[-1][1]), "min %.3f max %.3f" % (min(y for _, y in pts), max(y for _, y in pts)), flush=True); g.marks(pts, m)
    g.save("regular.tex")


def solve(g, lo, hi):  # g(lo) > 0 > g(hi)
    for _ in range(200):
        mid = (lo + hi) / 2
        if g(mid) > 0: lo = mid
        else: hi = mid
    return lo


if want("gain"):  # F_c - F over all spectra with n = 3, one Bell pair
    N = 60; cells = []
    for a in range(N // 3, N + 1):
        for b in range((N - a + 1) // 2, min(a, N - a) + 1):
            p = (a / N, b / N, (N - a - b) / N); cells.append((a / N, b / N, fc(p, B) - over(p, B)))
    m = max(c[2] for c in cells); print("gain: %d spectra, largest %.5f at p1 %.3f p2 %.3f; zero on %d" % (len(cells), m, *[c[:2] for c in cells if c[2] == m][0], sum(c[2] < 1e-9 for c in cells)))
    g = Plot(0.3, 1.02, -0.02, 0.52, 9.0, 5.4); w, h = 9.0 / 0.72 / N, 5.4 / 0.54 / N
    for x, y, d in cells:
        s = round(80 * d / 0.035); g.o.append("\\filldraw[draw=black!25,very thin,fill=black!%d] %s ++(%.3f,%.3f) rectangle +(%.3f,%.3f);" % (s if d > 1e-9 else 0, g.xy(x, y), -w / 2, -h / 2, w, h))
    F, ps = best(B, 3, 5, 1500); g.o.append("\\draw[very thick,fill=white] %s circle (0.1);" % g.xy(ps[0], ps[1]))
    for k in range(4): g.o.append("\\filldraw[draw=black!25,fill=black!%d] (9.4,%.2f) rectangle +(0.35,0.5); \\node[right] at (9.8,%.2f) {$%.2f$};" % (round(80 * k / 3.5), 1 + 0.5 * k, 1.25 + 0.5 * k, 0.01 * k))
    g.ticks([(x, "$%.1f$" % x) for x in (0.4, 0.6, 0.8, 1)], [(y, "$%.1f$" % y) for y in (0, 0.1, 0.2, 0.3, 0.4, 0.5)], "$p_1$", "$p_2$"); g.save("gain.tex")

if want("steps"):  # partial sums of A^m p - p for a state that is best with communication
    mu, n = (0.7, 0.3), 40
    F, v = hop(mu, n, 300); w = [x * x for x in v]; idx = [(i, j) for _, i, j in top(w, mu, n)]; t2 = [w[i] * mu[j] / w[r] for r, (i, j) in enumerate(idx)]
    A = lambda x: [mu[j] * x[i] / t2[r] for r, (i, j) in enumerate(idx)]
    i0 = min(i for i in range(n - 1) if abs(t2[i + 1] - t2[i]) < 1e-5 and w[i] > w[i + 1] * (1 + 1e-6)); print("steps: flattened at", i0 + 1)
    d = [0.0] * n; d[i0], d[i0 + 1] = -1.0, 1.0; tot = d[:]
    for _ in range(30): d = A(d); tot = [a + b for a, b in zip(tot, d)]
    eps = w[i0] - w[i0 + 1]
    while True:
        p = [a + eps * b for a, b in zip(w, tot)]
        if all(a >= b for a, b in zip(p, p[1:])) and [(i, j) for _, i, j in top(p, mu, n)] == idx: break
        eps /= 2
    print("steps: F* %.9f, F*-Fc %.1e, F*-F %.1e" % (F, F - fc(p, mu), F - over(p, mu)))
    curves, x = [], p
    for m in range(1, 7):
        x = A(x); s, c = 0.0, []
        for a, b in zip(x, p): s += a - b; c.append(s / eps)
        curves.append(c)
    print("steps: change of the curve at each m", ["%.2f" % max(abs(a - b) for a, b in zip(u, v)) for u, v in zip(curves, curves[1:])])
    top_y = max(map(max, curves)); g = Plot(0, 41, 0, 1.1)
    for m in (3, 2, 1):
        pts = [q for k, y in enumerate(curves[m - 1], 1) for q in ((k - 0.5, y / top_y), (k + 0.5, y / top_y))]
        g.o.append("\\fill[black!%d] %s -- %s -- %s -- cycle;" % (20 * (4 - m), g.xy(0.5, 0), " -- ".join(g.xy(*q) for q in pts), g.xy(40.5, 0)))
    for m in range(1, 4): g.o.append("\\filldraw[fill=black!%d] (9.4,%.2f) rectangle +(0.35,0.35); \\node[right] at (9.85,%.2f) {$m=%d$};" % (20 * (4 - m), 0.7 * m, 0.7 * m + 0.17, m))
    g.ticks([(x, "$%d$" % x) for x in (1, 10, 20, 30, 40)], [(0, "$0$"), (0.5, "$0.5$"), (1, "$1$")], "$k$", "gain in the first $k$ entries"); g.save("steps.tex")

if want("two"):  # n = 3, mu = (1/2, 1/2 - s, s): the two orders that compete
    r = math.sqrt(0.5); FA = (1 + r) / 2
    FB = lambda s: solve(lambda T: 2 * r + (0.5 - s) / (T - 0.5 / T) - T, r + 1e-9, 5) / 2
    S = [k / 200 for k in range(0, 51)]; s0 = 1.5 - math.sqrt(2); g = Plot(0, 0.25, 0.80, 0.88)
    g.line([(s, FB(s)) for s in S if s < s0] + [(s0, FA), (0.25, FA)]); g.line([(0, FA), (s0, FA)], "dashed"); g.line([(s0, FA)] + [(s, FB(s)) for s in S if s > s0], "dashed")
    chk = []
    for s in (0.02, 0.05, 0.08, 0.11, 0.15, 0.2, 0.24):
        N = 240; q = (0.5, 0.5 - s, s); chk.append((s, max(over((a / N, b / N, (N - a - b) / N), q) for a in range(N // 2, N + 1) for b in range((N - a + 1) // 2, min(a, N - a) + 1))))
    print("two: largest gap between grid and formula %.1e" % max(abs(y - max(FA, FB(s))) for s, y in chk)); g.marks(chk, "o"); g.marks([(s0, FA)], "s")
    g.ticks([(x, "$%g$" % x) for x in (0, 0.05, 0.1, 0.15, 0.2, 0.25)], [(y, "$%.2f$" % y) for y in (0.80, 0.82, 0.84, 0.86, 0.88)], "$\\mu_3$", "overlap"); g.save("two.tex")


def masses(K):  # best state for one Bell pair, n = 2^K: weight of the ranks 1, 2, 3-4, 5-8, ...
    F = exact(K); x = [1.0]; off = [1 / (2 * math.sqrt(2))] + [0.5] * (K - 1); x.append((F - math.sqrt(0.5)) / off[0])
    for k in range(1, K): x.append((F * x[k] - off[k - 1] * x[k - 1]) / off[k])
    z = sum(a * a for a in x); return [a * a / z for a in x], F * x[K] - off[K - 1] * x[K - 1]


if want("shape"):
    g = Plot(0, 1, 0, 2.2); g.line([(k / 100, 2 * math.sin(math.pi * k / 100) ** 2) for k in range(101)], "dashed")
    for K, m in ((8, "t"), (32, "s"), (128, "o")):
        M_, res = masses(K); print("shape: K %d, last equation %.1e, sum %.12f" % (K, res, sum(M_)))
        g.marks([(k / K, K * y) for k, y in enumerate(M_) if K < 100 or k % 4 == 0], m)
    g.ticks([(x, "$%g$" % x) for x in (0, 0.25, 0.5, 0.75, 1)], [(y, "$%g$" % y) for y in (0, 0.5, 1, 1.5, 2)], "$k/K$", "$K\\,m_k$"); g.save("shape.tex")

if want("threshold"):
    best2 = [0.5] + [exact(K) ** 2 for K in range(1, 9)]; har = [merged([1 / i for i in range(1, 2 ** K + 1)], B) ** 2 for K in range(9)]
    need = [(K, best2[K - 1] / best2[K]) for K in range(1, 9)]
    print("threshold: best", ["%.3f" % x for x in best2], "i^-1/2", ["%.3f" % x for x in har], "purity", ["%.3f" % y for _, y in need])
    g = Plot(-0.4, 8.4, 0.45, 1.0); g.marks(list(enumerate(best2)), "o"); g.marks(list(enumerate(har)), "t"); g.marks(need, "s")
    g.ticks([(x, "$%d$" % x) for x in range(9)], [(y, "$%.1f$" % y) for y in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0)], "shared qubits on each side", "fidelity"); g.save("threshold.tex")

if want("ratio"):
    f2 = [seq2(i) for i in range(1, 2 ** 17 + 1)]; g = Plot(5.5, 17.5, 0.0, 8.0); g.line([(5.5, math.pi ** 2 / 2), (17.5, math.pi ** 2 / 2)], "dashed")
    for mu, m in ((B, "o"), (M, "s"), ((0.5, 0.3, 0.2), "t")):
        e = [(K, (1 - merged(sorted(f2[:2 ** K], reverse=True), mu)) * (K * math.log(2) / ent(mu)) ** 2) for K in range(6, 18)]
        print("ratio", mu, ["%.2f" % y for _, y in e], flush=True); g.marks(e, m)
    g.ticks([(x, "$2^{%d}$" % x) for x in (6, 8, 10, 12, 14, 16)], [(y, "$%d$" % y) for y in (0, 2, 4, 6, 8)], "$n$", "$(1-F)\\ln^2 n/S^2$"); g.save("ratio.tex")


# ---- the figures of the checks: they read the logs of the programs of the same names ----
tk = lambda lo, hi, st=1: [(y, "$%d$" % y) for y in range(lo, hi + 1, st)]
lg = lambda lo, hi, st=1: [(y, "$10^{%d}$" % y) for y in range(lo, hi + 1, st)]

if want("lu"):
    rows = []
    for ln in open("locc_equals_lu.log"):
        m = re.match(r"n=(\d+) mu=\(([^)]*)\) LU (\S+) LOCC search (\S+) diff (\S+)", ln)
        if m: rows.append((int(m.group(1)), float(m.group(5)) / 1e-16))
    assert len(rows) == 14
    grp, last, k = [[], [], []], 99, -1
    for c, (n, d) in enumerate(rows, 1):
        if n <= last: k += 1
        last = n; grp[k].append((c, d))
    print("lu: groups", [len(x) for x in grp], "largest %.1f e-16" % max(abs(d) for _, d in rows))
    g = Plot(0.5, 14.5, -2, 4, 9.0, 3.6); g.line([(0.5, 0), (14.5, 0)], "dashed")
    for pts, m in zip(grp, "ost"): g.marks(pts, m)
    g.ticks(tk(1, 14), tk(-2, 4, 2), "random target", "difference in units of $10^{-16}$"); g.save("lu.tex")

if want("orders"):
    d = {}
    for ln in open("all_orders.log"):
        m = re.match(r"mu \(([^)]*)\) n (\d+) state found (\S+) orders (\d+)", ln)
        if m: d.setdefault(m.group(1), []).append((int(m.group(2)), float(m.group(3))))
    assert len(d) == 3
    print("orders:", {k: [round(y, 4) for _, y in v] for k, v in d.items()})
    g = Plot(2, 18, 0.92, 0.99, 9.0, 4.4)
    for pts, m in zip(d.values(), "ost"): g.line(pts, "thin"); g.marks(pts, m)
    g.ticks([(x, "$%d$" % x) for x in (4, 8, 12, 16)], [(y, "$%.2f$" % y) for y in (0.92, 0.94, 0.96, 0.98)], "$n$", "best overlap $F$"); g.save("orders.tex")

if want("maxima"):
    cs = []
    for ln in open("local_maxima.log"):
        m = re.match(r"mu \(([^)]*)\) n (\d+) solutions found (\d+) \[([^\]]*)\] largest error in t_i \+ D_i = 2F: (\S+)", ln)
        if m: cs.append((int(m.group(2)), sorted({float(x.strip("' ")) for x in m.group(4).split(",")}, reverse=True), float(m.group(5))))
    assert len(cs) == 6
    known = {}  # best values from all orders
    for ln in open("all_orders.log"):
        m = re.match(r"mu \(([^)]*)\) n (\d+) state found (\S+) orders", ln)
        if m: known[m.group(1), int(m.group(2))] = float(m.group(3))
    names = [re.match(r"mu \(([^)]*)\) n (\d+)", ln).groups() for ln in open("local_maxima.log") if ln.startswith("mu")]
    top6 = [max(vals[0], known.get((mu, int(k)), 0)) for (mu, k), (n, vals, e) in zip(names, cs)]
    pts = [(c, math.log10(b - v)) for c, ((n, vals, e), b) in enumerate(zip(cs, top6), 1) for v in vals if b - v > 5e-7]
    print("maxima: gaps to the best, log10", [round(y, 2) for _, y in pts])
    g = Plot(0.5, 6.5, -5, -1, 9.0, 4.4); g.marks(pts, "o")
    g.ticks([(c, "$%d$" % n) for c, (n, _, _) in enumerate(cs, 1)], lg(-5, -1), "$n$", "distance below the best value of $F$"); g.save("maxima.tex")
    pts = [(c, math.log10(e)) for c, (n, _, e) in enumerate(cs, 1)]
    print("maxima: residuals log10", [round(y, 2) for _, y in pts])
    g = Plot(0.5, 6.5, -16, -12, 9.0, 3.6); g.marks(pts, "s")
    g.ticks([(c, "$%d$" % n) for c, (n, _, _) in enumerate(cs, 1)], lg(-16, -12), "$n$", "largest error"); g.save("maxres.tex")

if want("convert"):
    cv = []
    for ln in open("best_states_convert.log"):
        if ln.startswith("mu"): cv.append([])
        m = re.match(r"\s+flatten at i =\s*(\d+): F\* - F_c =\s*(\S+), F\* - F =\s*(\S+), steps of A to the best state (\d+), partial sums grow: (\w+)", ln)
        if m: cv[-1].append((int(m.group(1)), float(m.group(2)), float(m.group(3)), int(m.group(4)), m.group(5) == "True"))
    assert len(cv) == 4 and all(r[4] for c in cv for r in c)
    print("convert: rows", [len(c) for c in cv], "steps up to", max(r[3] for c in cv for r in c))
    gap = [[(r[0], math.log10(r[2])) for r in c if r[2] > 1e-13] for c in cv]
    g = Plot(0, 40, -12.5, -4, 9.0, 4.6)
    for pts, m in zip(gap, "otsd"): g.marks(pts, m)
    g.ticks([(x, "$%d$" % x) for x in (0, 10, 20, 30, 40)], lg(-12, -4, 2), "place $i$ of the flat stretch", "$F^*-F$"); g.save("convgap.tex")
    print("convert: omitted gaps", sum(1 for c in cv for r in c if r[2] <= 1e-13), "smallest shown", min(y for p in gap for _, y in p))
    g = Plot(0, 40, -0.4, 3.4, 9.0, 3.4)
    for c, m in zip(cv, "otsd"): g.marks([(r[0], r[3]) for r in c], m)
    g.ticks([(x, "$%d$" % x) for x in (0, 10, 20, 30, 40)], tk(0, 3), "place $i$ of the flat stretch", "steps of $A$"); g.save("convsteps.tex")
    fc = [[(r[0], math.log10(abs(r[1]))) for r in c if abs(r[1]) > 0] for c in cv]
    g = Plot(0, 40, -16.5, -10, 9.0, 4.0)
    for pts, m in zip(fc, "otsd"): g.marks(pts, m)
    g.ticks([(x, "$%d$" % x) for x in (0, 10, 20, 30, 40)], lg(-16, -10, 2), "place $i$ of the flat stretch", "$|F^*-F_c|$"); g.save("convfc.tex")
    print("convert: |F*-F_c| range", round(min(y for p in fc for _, y in p), 2), round(max(y for p in fc for _, y in p), 2))

if want("tabseq"):
    tb = {}
    for ln in open("table_sequence.log"):
        m = re.match(r"n=2\^(\d+) \(([^)]*)\) error (\S+) leading (\S+) regular bound (\S+)", ln)
        if m: tb.setdefault(m.group(2), []).append((int(m.group(1)), float(m.group(3)), float(m.group(4)), float(m.group(5))))
    assert len(tb) == 2
    g = Plot(8, 22, 0, 1.6, 9.0, 4.4); g.line([(8, 1), (22, 1)], "dashed")
    for (mu, v), (m1, m2) in zip(tb.items(), (("o", "t"), ("s", "d"))):
        g.marks([(K, e / a) for K, e, a, b in v], m1); g.marks([(K, e / b) for K, e, a, b in v], m2)
        print("tabseq", mu, ["%.2f" % (e / a) for K, e, a, b in v], ["%.2f" % (e / b) for K, e, a, b in v])
    g.ticks([(x, "$2^{%d}$" % x) for x in (9, 15, 21)], [(y, "$%.1f$" % y) for y in (0, 0.4, 0.8, 1.2, 1.6)], "$n$", "ratio"); g.save("tabseq.tex")
