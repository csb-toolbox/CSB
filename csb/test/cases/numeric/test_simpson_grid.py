import numpy as np

from csb.numeric import simpson_2d


def test_simpson_grid():
    assert simpson_2d(np.ones((5, 5))) == 16
    x, y = np.indices((3, 5))
    np.testing.assert_allclose(simpson_2d(x**2 + y**2), 160 / 3.0)
