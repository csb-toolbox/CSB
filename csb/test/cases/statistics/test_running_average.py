import numpy as np

from csb.statistics import running_average


def test_running_average():
    values = np.array([1., 3., 5.])
    np.testing.assert_allclose(running_average(values, 2), [2., 4.])
    np.testing.assert_allclose(running_average(values, 3), [3.])
