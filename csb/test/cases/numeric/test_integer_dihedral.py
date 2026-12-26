import numpy as np

from csb.numeric import dihedral_angle


def test_integer_dihedral():
    points = np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, 0, 1]])
    assert abs(dihedral_angle(*points)) == 90
