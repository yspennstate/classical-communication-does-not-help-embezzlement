"""F*(n, mu) for a target of rank two, settled by going through every order.

For an order of the products p_i mu_j let Q be the form sum_r sqrt(mu_j) v_r v_i,
(i, j) being the pair at place r. F*(n, mu) is the largest eigenvalue of Q over
all orders. The graph of Q is a forest with loops, so 2F - 2Q is positive
definite exactly when the pivots
    d_r = 2F - 2 sqrt(mu_1) [loop at r] - sum over children s of r of mu_j / d_s,
computed from r = n down to 1, are positive. proves_upper(F) tests all orders."""
import math
import random
import sys


def proves_upper(F, mu, n):
    """True if every order has largest eigenvalue < F. Also returns the number of orders."""
    a, b, loop = mu[0], mu[1], 2 * math.sqrt(mu[0])
    S = [0.0] * (n + 1)
    count = 0

    def down(r, i1, i2):
        nonlocal count
        if r == 0:
            count += 1
            return True
        d = 2 * F - S[r]
        if d <= 0:
            return False
        if i1 > i2:  # the pair at place r is (i1, 1)
            if i1 == r:
                if d <= loop or not down(r - 1, i1 - 1, i2):
                    return False
            else:
                S[i1] += a / d
                ok = down(r - 1, i1 - 1, i2)
                S[i1] -= a / d
                if not ok:
                    return False
        if i2 > 0:  # the pair at place r is (i2, 2)
            S[i2] += b / d
            ok = down(r - 1, i1, i2 - 1)
            S[i2] -= b / d
            if not ok:
                return False
        return True

    ok = all(down(n, n - k, k) for k in range(n // 2 + 1))
    return ok, count


def climb(v, mu, n, loops):
    c = [math.sqrt(m) for m in mu]
    F = 0
    for _ in range(loops):
        v.sort(reverse=True)
        z = math.sqrt(sum(x * x for x in v))
        v = [x / z for x in v]
        pairs = sorted([(-c[j] * x, i, j) for j in range(len(mu)) for i, x in enumerate(v)])[:n]
        G = -sum(x * q[0] for x, q in zip(v, pairs))
        if G - F < 1e-13:
            break
        F = G
        for _ in range(4):
            w = [0.4 * x for x in v]
            for r, (_, i, j) in enumerate(pairs):
                w[r] += c[j] * v[i]
                w[i] += c[j] * v[r]
            v = w
    return G, v


def hop(mu, n, hops, loops=400, seed=5):
    """basin hopping: disturb the best state found and climb again"""
    rng = random.Random(seed)
    best = max((climb([(i + 1) ** -e for i in range(n)], mu, n, loops) for e in (0.3, 0.5, 0.7, 1.0)), key=lambda z: z[0])
    for k in range(hops):
        s = rng.choice((0.03, 0.1, 0.3, 0.6))
        new = climb([x * math.exp(s * rng.gauss(0, 1)) for x in best[1]], mu, n, loops)
        if new[0] > best[0]:
            best = new
    return climb(best[1], mu, n, 20000)


if __name__ == "__main__":
    for mu in ((0.8, 0.2), (0.7, 0.3), (0.6, 0.4)):
        for n in (4, 8, 12, 16):
            F, v = hop(mu, n, 300)
            ok, count = proves_upper(F + 1e-7, mu, n)
            print("mu", mu, "n", n, "state found %.7f" % F, "orders", count, "none above it by 1e-7:", ok, flush=True)
