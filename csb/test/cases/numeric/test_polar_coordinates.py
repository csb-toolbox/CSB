import numpy as np

from csb.numeric import from_polar, polar


def test_polar_round_trip():
    for vector in ([1., 0., 1.], [0., 0., -1.], [-1., 2., -3., 4.]):
        result = from_polar(polar(np.array(vector)))
        np.testing.assert_allclose(result, vector, atol=1e-12)
