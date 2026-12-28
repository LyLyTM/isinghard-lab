"""isinghard-lab: census exact ve an instance permanent/hafnian."""
from .core import (
    permanent, permanent_ryser, hafnian, sign_matrices, sign_symmetric,
    census_stats, permanent_sign_census, hafnian_sign_census,
    gaussian_permanent_moment, submatrix_square_sum, submatrix_sum_census,
    leading_mass, window_share, tv_bad_fraction_bound, ryser_ops,
    outcome_counts,
)

__version__ = "0.1.0"
__all__ = [
    "permanent", "permanent_ryser", "hafnian", "sign_matrices",
    "sign_symmetric", "census_stats", "permanent_sign_census",
    "hafnian_sign_census", "gaussian_permanent_moment",
    "submatrix_square_sum", "submatrix_sum_census", "leading_mass",
    "window_share", "tv_bad_fraction_bound", "ryser_ops", "outcome_counts",
]
