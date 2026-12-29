# For random targets mu and small n: best overlap without communication (F*) against
# a direct search over catalysts p for the best LOCC fidelity (F_c).
# F_c(p) is exact: pool adjacent violators so that q_r/p_r increases, F_c = sum over blocks of sqrt(P Q).
import math, random, sys
random.seed(5)

def top(p, mu, n):
    a = sorted(((x * m, i, j) for j, m in enumerate(mu) for i, x in enumerate(p)), key=lambda z: (-z[0], z[2], z[1]))
    return a[:n]

def fc(p, mu):
    n = len(p); blocks = []
    for x, (q, _, _) in zip(p, top(p, mu, n)):
        P, Q = x, q
        while blocks and blocks[-1][1] * P >= Q * blocks[-1][0]:
            a, b = blocks.pop(); P += a; Q += b
        blocks.append((P, Q))
    return sum(math.sqrt(P * Q) for P, Q in blocks)

def lu(mu, n, starts=30, steps=400):
    best, arg = 0, None
    for _ in range(starts):
        v = sorted((random.random() ** 2 + 1e-3 for _ in range(n)), reverse=True)
        for _ in range(steps):
            t = top([x * x for x in v], mu, n); w = v[:]
            for r, (_, i, j) in enumerate(t):
                s = math.sqrt(mu[j]); w[r] += s * v[i]; w[i] += s * v[r]
            z = math.sqrt(sum(x * x for x in w)); v = sorted((x / z for x in w), reverse=True)
        p = [x * x for x in v]; f = sum(math.sqrt(x * q[0]) for x, q in zip(p, top(p, mu, n)))
        if f > best: best, arg = f, p
    return best, arg

def climb(mu, n, starts=8, steps=2500):
    best = 0
    for _ in range(starts):
        p = sorted((random.random() ** 3 for _ in range(n)), reverse=True); s = sum(p); p = [x / s for x in p]
        f = fc(p, mu); h = 0.5
        for _ in range(steps):
            c = sorted((x * math.exp(h * random.gauss(0, 1)) for x in p), reverse=True); s = sum(c); c = [x / s for x in c]
            g = fc(c, mu)
            if g > f: p, f = c, g; h = min(1, h * 1.5)
            else: h = max(1e-7, h * 0.93)
        best = max(best, f)
    return best

worst = -1
for case in range(14):
    n = 2 + case % 5; m = 2 + case % 3
    mu = sorted((random.random() ** 2 + 0.02 for _ in range(m)), reverse=True); s = sum(mu); mu = [x / s for x in mu]
    F, p = lu(mu, n); G = climb(mu, n); q = top(p, mu, n); t = [math.sqrt(x[0] / y) for x, y in zip(q, p)]
    worst = max(worst, G - F)
    print("n=%d mu=(%s) LU %.8f LOCC search %.8f diff %+.1e t increasing %s t1-sqrt(mu1) %+.0e" % (
        n, ", ".join("%.3f" % x for x in mu), F, G, G - F, all(b > a - 1e-7 for a, b in zip(t, t[1:])), t[0] - math.sqrt(mu[0])), flush=True)
print("largest LOCC - LU: %.1e" % worst)
