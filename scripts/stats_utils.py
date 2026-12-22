"""Interval estimators used by analysis.py."""
import numpy as np
from scipy import stats
from scipy.optimize import brentq

Z = stats.norm.ppf(0.975)


def clopper_pearson(x, n, level=0.95):
    a = 1 - level
    lo = 0.0 if x == 0 else stats.beta.ppf(a / 2, x, n - x + 1)
    hi = 1.0 if x == n else stats.beta.ppf(1 - a / 2, x + 1, n - x)
    return lo, hi


def wilson(x, n, z=Z):
    p = x / n
    c = (p + z * z / (2 * n)) / (1 + z * z / n)
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return c - h, c + h


def miettinen_nurminen(x1, n1, x2, n2, z=Z):
    """Score interval for p1 - p2 (Miettinen and Nurminen, 1985)."""
    p1, p2, n = x1 / n1, x2 / n2, n1 + n2

    def score(d):
        l3 = n
        l2 = (n1 + 2 * n2) * d - n - (x1 + x2)
        l1 = (n2 * d - n - 2 * x2) * d + (x1 + x2)
        l0 = x2 * d * (1 - d)
        q = l2**3 / (3 * l3) ** 3 - l1 * l2 / (6 * l3**2) + l0 / (2 * l3)
        r = np.sqrt(max(l2**2 / (3 * l3) ** 2 - l1 / (3 * l3), 0))
        u = np.sign(q) * r if q != 0 else r
        w = (np.pi + np.arccos(np.clip(q / u**3, -1, 1))) / 3 if u != 0 else 0
        r2 = np.clip(2 * u * np.cos(w) - l2 / (3 * l3), 0, 1)
        r1 = np.clip(r2 + d, 0, 1)
        v = (r1 * (1 - r1) / n1 + r2 * (1 - r2) / n2) * n / (n - 1)
        return (p1 - p2 - d) / np.sqrt(max(v, 1e-14))

    est = p1 - p2
    lo = brentq(lambda d: score(d) - z, -0.99999, est) if est > -1 else -1
    hi = brentq(lambda d: score(d) + z, est, 0.99999) if est < 1 else 1
    return lo, hi


def paired_difference(a, b, c, d, z=Z):
    """Newcombe (1998) method 10 interval for the paired difference (a+b)/n - (a+c)/n."""
    n = a + b + c + d
    p1, p2 = (a + b) / n, (a + c) / n
    l1, u1 = wilson(a + b, n, z)
    l2, u2 = wilson(a + c, n, z)
    den = np.sqrt((a + b) * (c + d) * (a + c) * (b + d))
    num = a * d - b * c
    if num > n / 2:
        num -= n / 2
    elif num >= 0:
        num = 0
    phi = num / den if den else 0
    e = p1 - p2
    lo = e - np.sqrt((p1 - l1) ** 2 - 2 * phi * (p1 - l1) * (u2 - p2) + (u2 - p2) ** 2)
    hi = e + np.sqrt((p2 - l2) ** 2 - 2 * phi * (p2 - l2) * (u1 - p1) + (u1 - p1) ** 2)
    return e, lo, hi


def mcnemar_exact(b, c):
    return stats.binomtest(min(b, c), b + c, 0.5).pvalue


def cohen_kappa(a, b, c, d):
    n = a + b + c + d
    po = (a + d) / n
    pe = ((a + b) * (a + c) + (c + d) * (b + d)) / n**2
    k = (po - pe) / (1 - pe)
    pa, pb = (a + b) / n, (a + c) / n
    p = np.array([[a, b], [c, d]]) / n
    r, s = np.array([pa, 1 - pa]), np.array([pb, 1 - pb])
    # Fleiss, Cohen and Everitt large-sample variance
    A = sum(p[i, i] * (1 - (r[i] + s[i]) * (1 - k)) ** 2 for i in range(2))
    B = (1 - k) ** 2 * sum(p[i, j] * (s[i] + r[j]) ** 2 for i in range(2) for j in range(2) if i != j)
    C = (k - pe * (1 - k)) ** 2
    se = np.sqrt(max(A + B - C, 0) / (n * (1 - pe) ** 2))
    return k, k - Z * se, k + Z * se


def welch(m1, s1, n1, m2, s2, n2):
    v1, v2 = s1**2 / n1, s2**2 / n2
    df = (v1 + v2) ** 2 / (v1**2 / (n1 - 1) + v2**2 / (n2 - 1))
    t = stats.t.ppf(0.975, df)
    d = m1 - m2
    return d, d - t * np.sqrt(v1 + v2), d + t * np.sqrt(v1 + v2)
