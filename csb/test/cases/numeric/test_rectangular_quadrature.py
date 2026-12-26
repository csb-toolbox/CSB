import numpy as np

from csb.numeric import log_trapezoidal_2d


def test_rectangular_quadrature():
    values = np.log(np.full((3, 4), 2.0))
    np.testing.assert_allclose(log_trapezoidal_2d(values), np.log(12))
    x = np.array([0., 1., 4.])
    y = np.array([0., 1., 2., 5.])
    np.testing.assert_allclose(log_trapezoidal_2d(values, x, y), np.log(40))
