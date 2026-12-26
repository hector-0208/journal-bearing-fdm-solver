"""Steady, dimensionless finite journal bearing with projected Gauss-Seidel."""

import numpy as np
from scipy.integrate import simpson


def analyze_journal_bearing(epsilon, L_D_ratio, M=88, N=22, *, tol=1e-5, max_iter=30000):
    """Return P[theta, z], theta in radians, dimensionless load and angle in degrees.

    M and N include both endpoints. The absolute tolerance measures the largest
    pressure change in one complete sweep, after projection at each node.
    """
    if not 0 <= epsilon < 1:
        raise ValueError("eccentricity ratio must satisfy 0 <= epsilon < 1")
    if not np.isfinite(L_D_ratio) or L_D_ratio <= 0:
        raise ValueError("L/D must be finite and positive")
    if M < 4 or N < 3:
        raise ValueError("use at least 4 circumferential and 3 axial nodes")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be finite and positive")

    theta = np.linspace(0.0, 2.0 * np.pi, M)
    z = np.linspace(0.0, 1.0, N)
    d_theta, dz = float(theta[1]), float(z[1])
    C = 0.25 * (1.0 / L_D_ratio) ** 2 * (d_theta / dz) ** 2
    denominator = 2.0 * (1.0 + C)

    # These coefficients depend on theta alone. Use native floats for the
    # sequential point updates and convert to an array once for integration.
    sin_theta, cos_theta = np.sin(theta), np.cos(theta)
    h = 1.0 + epsilon * cos_theta
    drift = (3.0 * d_theta / (2.0 * h) * epsilon * sin_theta).tolist()
    source = (epsilon * sin_theta / h**3 * d_theta**2).tolist()
    pressure = [[0.0] * N for _ in range(M)]

    for _ in range(max_iter):
        max_update = 0.0
        # Leave all four edges at ambient pressure.
        for i in range(1, M - 1):
            west, row, east = pressure[i - 1], pressure[i], pressure[i + 1]
            for j in range(1, N - 1):
                candidate = (
                    (east[j] + west[j])
                    - drift[i] * (east[j] - west[j])
                    + source[i]
                    + C * (row[j + 1] + row[j - 1])
                ) / denominator
                # Project now so the next node sees the cavitation constraint.
                new = max(candidate, 0.0)
                max_update = max(max_update, abs(new - row[j]))
                row[j] = new
        if max_update < tol:
            break
    else:
        raise RuntimeError(
            f"No convergence after {max_iter} sweeps for epsilon={epsilon}, "
            f"L/D={L_D_ratio}, grid={M}x{N}, tol={tol:g}"
        )

    P = np.asarray(pressure)
    W_x = simpson(simpson(P * sin_theta[:, None], x=z, axis=1), x=theta)
    W_y = -simpson(simpson(P * cos_theta[:, None], x=z, axis=1), x=theta)
    return P, theta, np.sqrt(W_x**2 + W_y**2), np.degrees(np.arctan2(W_x, W_y))
