"""Benchmark census isinghard-lab: 10 bang, exact Fraction."""
import math
import time
from fractions import Fraction

from isinghard_lab import (
    permanent_sign_census, hafnian_sign_census, gaussian_permanent_moment,
    submatrix_sum_census, window_share, tv_bad_fraction_bound, ryser_ops,
    outcome_counts,
)


def main():
    t0 = time.time()
    print("== 1. Permanent census dau m=1..4 ==")
    for m in range(1, 5):
        s = permanent_sign_census(m)
        print(f"m={m} N={s['n']} E[Per^2]={s['mean2']} (m!={math.factorial(m)}) "
              f"E[Per^4]={s['mean4']} ratio={s['kurtosis_ratio']} "
              f"P(Per=0)={s['zero_share']}")
    print("\n== 2. Hafnian census dau 2m=2,4,6 ==")
    for m in range(1, 4):
        s = hafnian_sign_census(m)
        print(f"2m={2*m} N={s['n']} E[Haf^2]={s['mean2']} "
              f"((2m-1)!!={math.prod(range(1, 2*m, 2))}) E[Haf^4]={s['mean4']} "
              f"ratio={s['kurtosis_ratio']} P(Haf=0)={s['zero_share']}")
    print("\n== 3. Moment Gaussian E[Per^2], E[Per^4] (Wick) m=1..3 ==")
    for m in range(1, 4):
        e2 = gaussian_permanent_moment(m, 2)
        e4 = gaussian_permanent_moment(m, 4)
        print(f"m={m} E2={e2} E4={e4} ratio={Fraction(e4, e2*e2)}")
    print("\n== 4. Tong Per^2 ma tran con, census dau n=4 ==")
    for m in range(1, 5):
        s = submatrix_sum_census(4, m)
        print(f"m={m} mean={s['mean']} relvar={s['rel_var']} "
              f"min={s['min']} max={s['max']} "
              f"P(S>=mean/2)={s['share_ge_half_mean']} "
              f"PZ>={s['paley_zygmund_half']}")
    print("\n== 5. Cua so m0, n=m0^2, lam=m0 (t=(m0 n)^-1/2) ==")
    for m0 in (2, 3, 4, 5, 6, 8, 10, 16, 25):
        w = window_share(m0 * m0, m0)
        print(f"m0={m0} n={m0*m0} cua so {w['window'][0]}..{w['window'][-1]} "
              f"share={float(w['share']):.4f} mode={w['mode']}")
    print("\n== 6. Cua so lech thang: lam co dinh, n tang ==")
    for lam in (1, 2, 4, 9):
        row = []
        for n in (8, 16, 32, 64, 128):
            row.append(f"n={n}:{float(window_share(n, lam)['share']):.3f}")
        print(f"lam={lam} " + " ".join(row))
    print("\n== 7. Sampler TV eps=1/n^2: chan ti le ket qua xau trong cua so ==")
    for n in (25, 100, 400):
        b = tv_bad_fraction_bound(Fraction(1, n * n), Fraction(3, 4))
        print(f"n={n} bad<={b} ~ {float(b):.2e}")
    print("\n== 8. Ryser m2^m so m! ==")
    for m in (5, 10, 15, 20, 30):
        print(f"m={m} ryser={ryser_ops(m)} m!/ryser={float(Fraction(math.factorial(m), ryser_ops(m))):.3g}")
    print("\n== 9. So ket qua lop m: hai phia so tong quat ==")
    for n, m in [(10, 2), (10, 3), (25, 5), (100, 10)]:
        bip, gen = outcome_counts(n, m)
        print(f"n={n} m={m} bip={bip} general={gen} ratio={float(Fraction(gen, bip)):.3f}")
    print("\n== 10. Xac suat trung binh moi ket qua o t=(mn)^-1/2 (float) ==")
    for n, m in [(25, 5), (100, 10), (400, 20)]:
        p = (1.0 / (m * n)) ** m * math.factorial(m)
        print(f"n={n} m={m} p_mean~{p:.3e} ket qua={math.comb(n, m)**2}")
    print(f"\nTong thoi gian: {time.time() - t0:.2f} giay")


if __name__ == "__main__":
    main()
