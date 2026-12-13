"""3D inlet example: model estimate of delta(t) = ||u^0(t) - u^eps(t)||_L2 (eps = 1e-6).

Model: a particle that reaches x entered the inlet a time x earlier. Its transverse coordinates
(eta, zeta) = (y + x/4, z + x/8) are displaced by a Gaussian with covariance
    Sigma(x) = 2 eps x C,   C = [[17/16, 1/32], [1/32, 65/64]],
because the physical diffusion is isotropic in (x, y, z) and eta, zeta also depend on x.
    u^eps ~ e^{-x} u_in(t - x) (1_sq * G_Sigma)(eta, zeta),   sq = (5/8, 6/8)^2, w = 1/8.
For sigma_i << w:  int int (1_sq - 1_sq * G_Sigma)^2 = w (2 - sqrt 2) sqrt(2/pi) (sigma_1 + sigma_2)
(the cross term of Sigma cancels). Hence
    delta(t)^2 = (2 - sqrt 2)(k1 + k2)/(4 sqrt pi) sqrt(eps) int_0^min(t,1) e^{-2x} u_in(t-x)^2 sqrt(x) dx,
k1 = sqrt(17)/4, k2 = sqrt(65)/8. k1 = k2 = 1 gives the isotropic (faces-only) estimate of the
first revision. The script prints both and checks the closed form against a 2D convolution.
Usage: python3 ex3d_model_error.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.signal import fftconvolve

eps, w = 1e-6, 1 / 8.0
C = np.array([[17 / 16, 1 / 32], [1 / 32, 65 / 64]])
k1, k2 = np.sqrt(C[0, 0]), np.sqrt(C[1, 1])


def uin(s):
    if s < 0:
        return 0.0
    if s <= 1:
        return np.sin(np.pi * s / 2)
    if s <= 2:
        return 1.0
    return np.sin(np.pi * (s - 1) / 2)


def delta(t, ka, kb):
    c = (2 - np.sqrt(2)) * (ka + kb) / (4 * np.sqrt(np.pi)) * np.sqrt(eps)
    pts = [p for p in (t - 2, t - 1) if 0 < p < min(t, 1)]
    val = quad(lambda x: np.exp(-2 * x) * uin(t - x) ** 2 * np.sqrt(x), 0, min(t, 1),
               points=pts or None, limit=200)[0]
    return np.sqrt(c * val)


def check_closed_form(x=0.64):
    S = 2 * eps * x * C
    s1, s2 = np.sqrt(S[0, 0]), np.sqrt(S[1, 1])
    h, L = s1 / 12, 10 * max(s1, s2)
    g = np.arange(-L, w + L, h)
    X, Y = np.meshgrid(g, g, indexing="ij")
    one = ((X > 0) & (X < w) & (Y > 0) & (Y < w)).astype(float)
    k = np.arange(-8 * s1, 8 * s1 + h, h)
    KX, KY = np.meshgrid(k, k, indexing="ij")
    Si = np.linalg.inv(S)
    G = np.exp(-0.5 * (Si[0, 0] * KX ** 2 + 2 * Si[0, 1] * KX * KY + Si[1, 1] * KY ** 2))
    p = fftconvolve(one, G / G.sum(), mode="same")
    num = np.sum((one - p) ** 2) * h * h
    closed = w * (2 - np.sqrt(2)) * np.sqrt(2 / np.pi) * (s1 + s2)
    return num, closed


if __name__ == "__main__":
    num, closed = check_closed_form()
    print(f"closed form check at x = 0.64: 2D convolution {num:.5e}, closed form {closed:.5e}, "
          f"ratio {num / closed:.4f}")
    print("   t   delta (tensor)   delta (isotropic)   ratio")
    for t in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        a, b = delta(t, k1, k2), delta(t, 1.0, 1.0)
        print(f" {t:.1f}   {a:.4e}       {b:.4e}          {a / b:.5f}")
