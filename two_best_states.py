"""n = 3 and mu = (1/2, sqrt2 - 1, 3/2 - sqrt2): two different best states."""
import math

from best_states_convert import locc, lu

r2 = math.sqrt(2)
mu = (0.5, r2 - 1, 1.5 - r2)
T = 1 + 1 / r2
a = [1, mu[1] / T**2, mu[2] / T**2]
b2 = mu[1] / (T - mu[0] / T) ** 2
b = [1, b2, mu[0] * b2 / T**2]
for name, x in (("first", a), ("second", b)):
    x = [y / sum(x) for y in x]
    print(name, ["%.6f" % y for y in x], "F = %.12f  F_c = %.12f" % (lu(x, mu), locc(x, mu)))
N = 1500
best = max((lu([i / N, j / N, (N - i - j) / N], mu), i / N, j / N)
           for i in range(N // 3, N + 1) for j in range((N - i + 1) // 2, min(i, N - i) + 1))
print("grid maximum of F %.9f at p1 = %.4f, p2 = %.4f; T/2 = %.9f" % (best + (T / 2,)))
