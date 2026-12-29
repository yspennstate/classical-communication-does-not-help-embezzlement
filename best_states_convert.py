"""States that are best with communication, and the best state for local
unitaries that each of them can be turned into.

F is the best overlap with local unitaries, F_c with LOCC (majorization form,
solved exactly by pooling neighbouring ranks). The map is
(A x)_r = mu_j x_i / t_r^2 with (i, j) the pair at place r."""
import math

from all_orders import hop


def order(p, mu, n):
    pairs = [(p[i] * mu[j], -i, -j) for i in range(len(p)) for j in range(len(mu))]
    pairs.sort(reverse=True)
    return [(-a, -b) for _, a, b in pairs[:n]], [x for x, _, _ in pairs[:n]]


def lu(p, mu):
    _, q = order(p, mu, len(p))
    return sum(math.sqrt(a * b) for a, b in zip(sorted(p, reverse=True), q))


def locc(p, mu):
    """max of sum sqrt(chi_r q_r) over chi majorizing p: pool until q/p increases."""
    p = sorted(p, reverse=True)
    _, q = order(p, mu, len(p))
    blocks = []
    for a, b in zip(p, q):
        blocks.append([a, b])
        while len(blocks) > 1 and blocks[-2][1] * blocks[-1][0] >= blocks[-1][1] * blocks[-2][0]:
            x = blocks.pop()
            blocks[-1][0] += x[0]
            blocks[-1][1] += x[1]
    return sum(math.sqrt(a * b) for a, b in blocks)


def best_lu(mu, n):
    F, v = hop(mu, n, 300)
    z = sum(x * x for x in v)
    p = sorted((x * x / z for x in v), reverse=True)
    return lu(p, mu), p


def partial(x):
    s, out = 0.0, []
    for a in x:
        s += a
        out.append(s)
    return out


if __name__ == "__main__":
    for mu, n in (((0.4, 0.35, 0.25), 3), ((0.6, 0.4), 24), ((0.7, 0.3), 40), ((0.5, 0.3, 0.2), 40)):
        F, w = best_lu(mu, n)
        idx, q = order(w, mu, n)
        t = [math.sqrt(a / b) for a, b in zip(q, w)]
        assert all(t[r] <= t[r + 1] + 1e-6 for r in range(n - 1)), "t not increasing"

        def A(x):
            return [mu[j] * x[i] / t[r] ** 2 for r, (i, j) in enumerate(idx)]

        print("mu", mu, "n", n, "best state found, F = %.9f" % F, " best with communication by search over w: %.9f" % locc(w, mu))
        shown = 0
        for i in range(n - 1):
            if t[i + 1] - t[i] > 1e-6 or w[i] - w[i + 1] < 1e-9:
                continue
            d = [0.0] * n
            d[i], d[i + 1] = -1.0, 1.0
            total, steps = d[:], 0
            while max(map(abs, d)) > 1e-12 and steps < 50:
                d = A(d)
                steps += 1
                total = [a + b for a, b in zip(total, d)]
            eps = 0.1 * (w[i] - w[i + 1])
            for _ in range(60):
                p = [a + eps * b for a, b in zip(w, total)]
                if all(p[k] >= p[k + 1] for k in range(n - 1)) and order(p, mu, n)[0] == idx:
                    break
                eps /= 2
            else:
                continue
            x, k = p, 0
            mono = True
            while max(abs(a - b) for a, b in zip(x, w)) > 1e-9 and k < 60:
                y = A(x)
                mono &= all(b >= a - 1e-9 for a, b in zip(partial(x), partial(y)))
                x, k = y, k + 1
            print("  flatten at i = %2d: F* - F_c = %8.1e, F* - F = %8.1e, steps of A to the best state %d, partial sums grow: %s"
                  % (i + 1, F - locc(p, mu), F - lu(p, mu), k, mono))
            shown += 1
        if not shown:
            print("  no flat stretch of t with unequal p")
