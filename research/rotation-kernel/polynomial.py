"""Exact polynomial composition for the Euler-angle domains."""

from verify import X, Y, Z, poly


def compose_xy(p, x, y):
    """Substitute the planar coordinates simultaneously while retaining z."""
    x_powers = [poly(1)]
    y_powers = [poly(1)]
    for _ in range(p.degree(X)):
        x_powers.append(x_powers[-1]*x)
    for _ in range(p.degree(Y)):
        y_powers.append(y_powers[-1]*y)
    z_powers = [poly(Z)**k for k in range(p.degree(Z)+1)]
    by_xy = {}
    for (i, j, k), coefficient in p.terms():
        by_xy[i, j] = by_xy.get((i, j), poly(0)) + coefficient*z_powers[k]
    result = poly(0)
    for (i, j), coefficient in by_xy.items():
        result += x_powers[i]*y_powers[j]*coefficient
    return result
