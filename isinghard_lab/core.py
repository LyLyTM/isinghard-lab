"""Census chinh xac ve co che an instance permanent/hafnian trong
dong luc hoc Ising thoi gian ngan.

Lab tu hinh thuc hoa, lay cam hung tu abstract arXiv:2612.40968
(Kang, Huh; nop 24/12/2026). Khong tai lap chung minh goc: coupling
Gaussian duoc thay bang census dau +-1 (Rademacher) liet ke toan bo,
va xac suat dau ra duoc thay bang so hang dan dau t^(2m) * Per^2
(hay Haf^2) chuan hoa lai. Moi so deu exact Fraction tru cho ghi ro.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import math
from functools import lru_cache


def permanent(mat):
    """Permanent bang dinh nghia tong tren hoan vi (exact)."""
    m = len(mat)
    total = 0
    for p in permutations(range(m)):
        prod = 1
        for i in range(m):
            prod *= mat[i][p[i]]
        total += prod
    return total


def permanent_ryser(mat):
    """Permanent bang cong thuc Ryser O(m 2^m), exact Fraction."""
    m = len(mat)
    total = Fraction(0)
    for mask in range(1 << m):
        cols = [j for j in range(m) if (mask >> j) & 1]
        prod = Fraction(1)
        for i in range(m):
            prod *= sum(mat[i][j] for j in cols)
        sign = (-1) ** (m - len(cols))
        total += sign * prod
    return total


def hafnian(mat):
    """Hafnian cua ma tran doi xung duong cheo 0: tong tren ghep cap hoan hao."""
    def rec(rem):
        if not rem:
            return 1
        i = rem[0]
        s = 0
        for k in range(1, len(rem)):
            j = rem[k]
            s += mat[i][j] * rec(rem[1:k] + rem[k + 1:])
        return s
    return rec(list(range(len(mat))))


def sign_matrices(m):
    for mask in range(1 << (m * m)):
        yield [[1 if (mask >> (i * m + j)) & 1 else -1
                for j in range(m)] for i in range(m)]


def sign_symmetric(n):
    """Ma tran doi xung duong cheo 0, ngoai duong cheo +-1."""
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
    for mask in range(1 << len(pairs)):
        a = [[0] * n for _ in range(n)]
        for t, (i, j) in enumerate(pairs):
            v = 1 if (mask >> t) & 1 else -1
            a[i][j] = a[j][i] = v
        yield a


def census_stats(values):
    """Trung binh cua binh phuong, luy thua 4, ti le 0 -- exact."""
    n = len(values)
    mean2 = Fraction(sum(v * v for v in values), n)
    mean4 = Fraction(sum(v ** 4 for v in values), n)
    zero = Fraction(sum(1 for v in values if v == 0), n)
    return {"n": n, "mean2": mean2, "mean4": mean4,
            "kurtosis_ratio": mean4 / mean2 ** 2 if mean2 else None,
            "zero_share": zero,
            "dist": dict(sorted(Counter(values).items()))}


@lru_cache(maxsize=None)
def permanent_sign_census(m):
    return census_stats([permanent(a) for a in sign_matrices(m)])


@lru_cache(maxsize=None)
def hafnian_sign_census(m):
    """Ma tran 2m x 2m."""
    return census_stats([hafnian(a) for a in sign_symmetric(2 * m)])


def gaussian_permanent_moment(m, k):
    """E[Per^k] cua ma tran Gaussian iid N(0,1) bang Wick (exact).

    E[prod X] tren cac o: 0 neu co o xuat hien le lan, nguoc lai
    tich (c-1)!! theo so lan xuat hien c cua tung o.
    """
    total = 0
    for sigmas in product(permutations(range(m)), repeat=k):
        cnt = Counter()
        for s in sigmas:
            for i in range(m):
                cnt[(i, s[i])] += 1
        prod = 1
        for c in cnt.values():
            if c % 2:
                prod = 0
                break
            prod *= math.prod(range(1, c, 2))
        total += prod
    return total


def submatrix_square_sum(mat, m):
    """Tong Per^2 tren moi ma tran con m x m (hang/cot chon tu mat)."""
    n = len(mat)
    s = 0
    for rows in combinations(range(n), m):
        for cols in combinations(range(n), m):
            s += permanent([[mat[i][j] for j in cols] for i in rows]) ** 2
    return s


@lru_cache(maxsize=None)
def submatrix_sum_census(n, m):
    sums = [submatrix_square_sum(a, m) for a in sign_matrices(n)]
    mean = Fraction(sum(sums), len(sums))
    var = Fraction(sum(s * s for s in sums), len(sums)) - mean ** 2
    return {"mean": mean, "formula_mean": math.comb(n, m) ** 2 * math.factorial(m),
            "rel_var": var / mean ** 2, "min": min(sums), "max": max(sums),
            "share_ge_half_mean": Fraction(
                sum(1 for s in sums if 2 * s >= mean), len(sums)),
            "paley_zygmund_half": Fraction(1, 4) / (1 + var / mean ** 2)}


def leading_mass(n, m, lam):
    """Khoi luong so hang dan dau cua lop m spin lat moi nhom.

    C(n,m)^2 ket qua, moi ket qua xac suat dan dau t^(2m) Per^2,
    E[Per^2] = m!, va lam = n^2 t^2 nen t^(2m) = (lam/n^2)^m.
    Chua chuan hoa: tong tren m vuot 1, phai chia lai (rescaling).
    """
    return Fraction(math.comb(n, m) ** 2 * math.factorial(m)) * Fraction(lam, n * n) ** m


def window_share(n, lam):
    """Ti le khoi luong dan dau nam trong cua so |m - lam| <= sqrt(lam)."""
    masses = {m: leading_mass(n, m, lam) for m in range(n + 1)}
    total = sum(masses.values())
    win = [m for m in masses if (m - lam) ** 2 <= lam]
    return {"window": win, "share": sum(masses[m] for m in win) / total,
            "mode": max(masses, key=masses.get), "total_mass": total,
            "window_outcomes": sum(math.comb(n, m) ** 2 for m in win)}


def tv_bad_fraction_bound(eps, window_mass_share, c=Fraction(1, 2)):
    """Chan tren ti le ket qua trong cua so ma sampler TV eps lam sai
    hon c lan xac suat trung binh cua cua so (Markov tren |q-p|).

    Tong |q-p| = 2 eps; ket qua xau dong gop > c * (share/N) moi
    ket qua, nen ti le xau <= 2 eps / (c * share).
    """
    return 2 * eps / (c * window_mass_share)


def ryser_ops(m):
    return m * 2 ** m


def outcome_counts(n, m):
    """So ket qua lop m: hai phia can bang C(n,m)^2, tong quat C(2n,2m)."""
    return math.comb(n, m) ** 2, math.comb(2 * n, 2 * m)
