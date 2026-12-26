import numpy as np

from csb.numeric import pad, trim


def test_grid_pad_trim():
    x = np.arange(12).reshape(2, 3, 2)
    padded = pad(x, (3, 4, 1))
    assert padded.shape == (4, 6, 2)
    np.testing.assert_array_equal(padded[1:3, 1:4, :], x)
    assert padded.sum() == x.sum()
    np.testing.assert_array_equal(trim(padded, (3, 4, 1)), x)
