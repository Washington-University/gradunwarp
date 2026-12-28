import os

import numpy as np
from numpy.testing import assert_array_almost_equal

from gradunwarp.core.unwarp_resample import cart2sph, eval_siemens_jacobian_mult, siemens_B
from gradunwarp.core import coeffs
from gradunwarp.core.utils import CoordsVector as CV

DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')


def test_siemens_B():
    gradfile = os.path.join(DATA_DIR, 'gradunwarp_coeffs.grad')

    siemens_coeffs = coeffs.get_coefficients('siemens', gradfile)
    R0 = siemens_coeffs.R0_m  * 1000

    vec = np.linspace(-300, 300, 60, dtype=np.float32)
    x, y ,z = np.meshgrid(vec, vec, vec)
    r, cos_theta, theta, phi = cart2sph(x, y, z)

    ref_b = np.load(os.path.join(DATA_DIR, 'siemens_B_output.npz'))

    for d in 'xyz':
        alpha_d = getattr(siemens_coeffs, "alpha_%s"%d)
        beta_d = getattr(siemens_coeffs, "beta_%s"%d)
        bd = siemens_B(alpha_d, beta_d, r, cos_theta, theta, phi, R0)

        # changes in legendre function is causing differences at 5th decimal
        assert_array_almost_equal(ref_b["b%s"%d], bd, decimal=5)


def test_siemens_jacobian():
    # A linear displacement has the same Jacobian everywhere. All nine
    # derivatives, the grid spacings and the grid sizes differ.
    dF = np.array([[0.1, 0.02, 0.03],
                   [0.04, 0.2, 0.05],
                   [0.06, 0.07, 0.3]])
    x, y, z = np.meshgrid(np.arange(5) * 1., np.arange(6) * 2., np.arange(7) * 3.)
    F = CV(*[dx * x + dy * y + dz * z for dx, dy, dz in dF])

    jacdet = eval_siemens_jacobian_mult(F, CV(1., 2., 3.))

    assert_array_almost_equal(jacdet, np.full(x.shape, np.linalg.det(np.eye(3) + dF)))
