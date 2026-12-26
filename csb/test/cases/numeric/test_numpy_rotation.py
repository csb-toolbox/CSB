import numpy as np

from csb.numeric import rotation_matrix


def test_numpy_rotation():
    matrix = rotation_matrix([0, 0, 1], np.pi / 2)
    np.testing.assert_allclose(matrix.T.dot(matrix), np.eye(3), atol=1e-12)
    np.testing.assert_allclose(matrix.dot([1, 0, 0]), [0, -1, 0], atol=1e-12)
