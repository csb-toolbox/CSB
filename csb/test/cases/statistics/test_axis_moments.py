import numpy as np

from csb.statistics import kurtosis, skewness


def test_axis_moments():
    data = np.array([[1., 2., 3., 6.], [10., 12., 14., 20.], [2., 5., 9., 12.]])
    for statistic in (skewness, kurtosis):
        for axis in (0, 1, -1):
            expected = np.apply_along_axis(statistic, axis, data)
            np.testing.assert_allclose(statistic(data, axis), expected, atol=1e-12)
