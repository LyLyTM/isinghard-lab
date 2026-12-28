import math
import unittest
from fractions import Fraction

from isinghard_lab import (
    permanent, permanent_ryser, hafnian, sign_matrices,
    permanent_sign_census, hafnian_sign_census, gaussian_permanent_moment,
    submatrix_sum_census, leading_mass, window_share,
    tv_bad_fraction_bound, ryser_ops, outcome_counts,
)


class TestPermanent(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(permanent([[1, 2], [3, 4]]), 10)
        self.assertEqual(permanent([[1, 1], [1, -1]]), 0)
        self.assertEqual(permanent([[2]]), 2)

    def test_ryser_matches_definition(self):
        for a in sign_matrices(3):
            self.assertEqual(permanent_ryser(a), permanent(a))

    def test_sign_census_mean2_is_factorial(self):
        for m in range(1, 5):
            s = permanent_sign_census(m)
            self.assertEqual(s["mean2"], math.factorial(m))

    def test_sign_census_zero_share(self):
        self.assertEqual(permanent_sign_census(2)["zero_share"], Fraction(1, 2))
        self.assertEqual(permanent_sign_census(3)["zero_share"], 0)
        self.assertEqual(permanent_sign_census(4)["zero_share"], Fraction(21, 64))

    def test_sign_census_m3_distribution(self):
        self.assertEqual(permanent_sign_census(3)["dist"],
                         {-6: 16, -2: 240, 2: 240, 6: 16})

    def test_sign_kurtosis_ratio(self):
        self.assertEqual(permanent_sign_census(3)["kurtosis_ratio"], Fraction(8, 3))
        self.assertEqual(permanent_sign_census(4)["kurtosis_ratio"], Fraction(11, 3))


class TestHafnian(unittest.TestCase):
    def test_known_values(self):
        self.assertEqual(hafnian([[0, 5], [5, 0]]), 5)
        a = [[0, 1, 2, 3], [1, 0, 4, 5], [2, 4, 0, 6], [3, 5, 6, 0]]
        self.assertEqual(hafnian(a), 1 * 6 + 2 * 5 + 3 * 4)

    def test_sign_census_mean2_double_factorial(self):
        for m in range(1, 4):
            s = hafnian_sign_census(m)
            self.assertEqual(s["mean2"], math.prod(range(1, 2 * m, 2)))

    def test_sign_hafnian_never_zero(self):
        # Tong cua (2m-1)!! so +-1 (so le so hang) luon le.
        for m in range(1, 4):
            self.assertEqual(hafnian_sign_census(m)["zero_share"], 0)


class TestGaussianMoments(unittest.TestCase):
    def test_moments(self):
        self.assertEqual([gaussian_permanent_moment(m, 2) for m in (1, 2, 3)],
                         [1, 2, 6])
        self.assertEqual([gaussian_permanent_moment(m, 4) for m in (1, 2, 3)],
                         [3, 24, 360])

    def test_gaussian_kurtosis_above_sign(self):
        for m in (2, 3):
            g = Fraction(gaussian_permanent_moment(m, 4),
                         gaussian_permanent_moment(m, 2) ** 2)
            self.assertGreater(g, permanent_sign_census(m)["kurtosis_ratio"])


class TestSubmatrixSum(unittest.TestCase):
    def test_mean_formula(self):
        for m in range(1, 5):
            s = submatrix_sum_census(4, m)
            self.assertEqual(s["mean"], s["formula_mean"])

    def test_relative_variance(self):
        self.assertEqual(submatrix_sum_census(4, 1)["rel_var"], 0)
        self.assertEqual(submatrix_sum_census(4, 2)["rel_var"], Fraction(1, 36))
        self.assertEqual(submatrix_sum_census(4, 4)["rel_var"], Fraction(8, 3))

    def test_half_mean_always_until_full_size(self):
        for m in (1, 2, 3):
            self.assertEqual(submatrix_sum_census(4, m)["share_ge_half_mean"], 1)
        self.assertEqual(submatrix_sum_census(4, 4)["share_ge_half_mean"],
                         Fraction(43, 64))


class TestWindow(unittest.TestCase):
    def test_leading_mass_m0(self):
        self.assertEqual(leading_mass(10, 0, 3), 1)

    def test_window_share_along_sqrt_scaling(self):
        for m0 in (4, 5, 10, 25):
            share = window_share(m0 * m0, m0)["share"]
            self.assertGreater(share, Fraction(3, 5))
            self.assertLess(share, Fraction(17, 20))

    def test_mode_below_center(self):
        for m0 in (5, 10, 25):
            self.assertLess(window_share(m0 * m0, m0)["mode"], m0)

    def test_total_leading_mass_exceeds_one(self):
        # Rescaling la bat buoc: tong so hang dan dau chua chuan hoa > 1.
        self.assertGreater(window_share(100, 10)["total_mass"], 1)


class TestHiding(unittest.TestCase):
    def test_tv_bound(self):
        self.assertEqual(
            tv_bad_fraction_bound(Fraction(1, 10000), Fraction(3, 4)),
            Fraction(1, 1875))

    def test_ryser_beats_factorial_from_m10(self):
        self.assertLess(ryser_ops(10), math.factorial(10))
        self.assertGreater(ryser_ops(5), math.factorial(5))

    def test_outcome_counts(self):
        bip, gen = outcome_counts(10, 3)
        self.assertEqual((bip, gen), (14400, 38760))
        self.assertGreater(gen, bip)


if __name__ == "__main__":
    unittest.main()
