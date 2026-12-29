"""Orders of the products p_i mu_j that satisfy all the equations of Lemma 6.

Random starts are improved by repeated sorting; the order reached is then fixed
and its state computed to machine precision. A run counts only if the state has
that order, t increases and t_i + D_i = 2F for every i. Solutions are told apart by their
spectra."""
import math
import random
import sys


def order(p, mu, n):
    c = sorted(((-p[i] * m, i, j) for i in range(n) for j, m in enumerate(mu)))[:n]
    return tuple((i, j) for _, i, j in c)


def power(v, mu, idx, steps):
    c = [math.sqrt(m) for m in mu]
    for k in range(steps):
        w = v[:]
        for r, (i, j) in enumerate(idx):
            w[r] += c[j] * v[i]
            w[i] += c[j] * v[r]
        z = math.sqrt(sum(x * x for x in w))
        w = [x / z for x in w]
        if k % 50 == 0 and max(abs(a - b) for a, b in zip(v, w)) < 1e-15:
            break
        v = w
    return v


def run(v, mu, n):
    last, same = None, 0
    for _ in range(400):
        v.sort(reverse=True)
        idx = order([x * x for x in v], mu, n)
        same = same + 1 if idx == last else 0
        last = idx
        if same > 12:
            break
        v = power(v, mu, idx, 6)
    v = power(v, mu, last, 20000)
    p = [x * x for x in v]
    now = [p[i] * mu[j] for i, j in order(p, mu, n)]  # equal products may stand in either order
    if any(a < b - 1e-12 for a, b in zip(p, p[1:])) or any(abs(a - p[i] * mu[j]) > 1e-12 for a, (i, j) in zip(now, last)):
        return None
    t = [math.sqrt(mu[j] * p[i] / p[r]) for r, (i, j) in enumerate(last)]
    F = sum(math.sqrt(p[r] * mu[j] * p[i]) for r, (i, j) in enumerate(last))
    D = [0.0] * n
    for r, (i, j) in enumerate(last):
        D[i] += mu[j] / t[r]
    err = max(abs(a + b - 2 * F) for a, b in zip(t, D))
    if err > 1e-6 or any(a > b + 1e-7 for a, b in zip(t, t[1:])):
        return None
    return F, last, p, t, err


def solutions(mu, n, starts, seed=3):
    rng, out = random.Random(seed), {}
    for _ in range(starts):
        e, s = rng.uniform(0.3, 1.6), rng.uniform(0.0, 0.8)
        res = run([(i + 1) ** (-e / 2) * math.exp(s * rng.gauss(0, 1)) for i in range(n)], mu, n)
        if res:
            out[tuple(round(x, 7) for x in res[2])] = res
    return sorted(out.values(), key=lambda z: -z[0])


if __name__ == "__main__":
    for mu, n, starts in (((0.7, 0.3), 8, 150), ((0.7, 0.3), 12, 150), ((0.7, 0.3), 20, 150), ((0.7, 0.3), 40, 60),
                          ((0.6, 0.4), 24, 60), ((0.8, 0.2), 12, 100)):
        sol = solutions(mu, n, starts)
        print("mu", mu, "n", n, "solutions found", len(sol), ["%.7f" % s[0] for s in sol[:6]],
              "largest error in t_i + D_i = 2F: %.0e" % max(s[4] for s in sol) if sol else "", flush=True)
