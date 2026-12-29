"""A state that is best with communication need not be best without it (n = 3, target of rank 3)."""
import math

MU = (0.4, 0.35, 0.25)


def products(p):
    return sorted((x * m for x in p for m in MU), reverse=True)


def unitary(p):
    return sum(math.sqrt(a * b) for a, b in zip(sorted(p, reverse=True), products(p)))


def locc(p):  # pool adjacent ranks until q/p increases
    pools = []
    for a, b in zip(sorted(p, reverse=True), products(p)):
        pools.append([a, b])
        while len(pools) > 1 and pools[-2][1] * pools[-1][0] > pools[-1][1] * pools[-2][0]:
            x = pools.pop()
            pools[-1][0] += x[0]
            pools[-1][1] += x[1]
    return sum(math.sqrt(a * b) for a, b in pools)


best = 0
N = 240
for i in range(N // 3, N + 1):
    for j in range((N - i + 1) // 2, min(i, N - i) + 1):
        p = (i / N, j / N, (N - i - j) / N)
        best = max(best, locc(p) if p[2] > 0 else unitary(p))
a = math.sqrt(MU[0])
c = math.cos(math.acos(a) / 2) ** 2
s = 1 - c
w = (c, s * MU[1] / (1 - MU[0]), s * MU[2] / (1 - MU[0]))
flat = (c, s / 2, s / 2)
print("formula (1+sqrt(mu1))/2 = %.6f, grid maximum with communication %.6f" % ((1 + a) / 2, best))
print("w    ", ["%.4f" % x for x in w], "F %.6f Fc %.6f" % (unitary(w), locc(w)))
print("flat ", ["%.4f" % x for x in flat], "F %.6f Fc %.6f" % (unitary(flat), locc(flat)))
