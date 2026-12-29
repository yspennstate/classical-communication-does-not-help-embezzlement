"""Errors 1 - F of the fixed sequence f(i) for the second table of the paper.

F is the sum over r of sqrt(p_r q_r). Both lists are taken in decreasing order; the products
are produced by merging the scaled copies of the sorted spectrum, so only one list is stored.
"""
import heapq
import math
import sys
from array import array


def spectrum(k):
    n = 1 << k
    u = array("d", bytes(8 * (n + 1)))
    for i in range(1, n + 1):
        u[i] = (u[i >> 1] + (i & 1)) / 2 if i > 1 else 0.5
    a = array("d", bytes(8 * n))
    for i in range(1, n + 1):
        s = math.sin(math.pi * (2 - math.log(u[i])) / (math.log(i) + 4))
        a[i - 1] = s * s / u[i]
    b = array("d", sorted(a, reverse=True))
    total = math.fsum(b)
    return b, total


def scaled(b, m):
    for x in b:
        yield -m * x


def error(b, total, mu):
    copies = [scaled(b, m) for m in mu]
    acc = 0.0
    parts = []
    for x, y in zip(b, heapq.merge(*copies)):
        acc += math.sqrt(-x * y)
        if acc > 1024 * total:
            parts.append(acc)
            acc = 0.0
    return 1 - (math.fsum(parts) + acc) / total


for k in [int(x) for x in sys.argv[1:]] or [9, 15]:
    b, total = spectrum(k)
    for mu in ((0.5, 0.5), (0.8, 0.2)):
        S = -sum(m * math.log(m) for m in mu)
        L = k * math.log(2)
        print("n=2^%d" % k, mu, "error %.6f" % error(b, total, mu), "leading %.6f" % ((math.pi * S / L) ** 2 / 2),
              "regular bound %.6f" % (S / (2 * L)), flush=True)
