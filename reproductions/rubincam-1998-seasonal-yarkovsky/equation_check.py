"""Independent check of Rubincam (1998), equations 9–16, near the Figure 4 minimum.

This diagnostic uses the printed real coefficients and Table 1 constants.
It is separate from the native OEL calculation in seasonal_transit.py.
"""
from math import cos, cosh, sin, sinh, sqrt
import json

from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def time_myr(radius_m, au_m=1.5e11, c=3e8, sigma=5.67e-8):
    rho, cp, conductivity = 3500, 750, 2.4

    def inverse_rate(a_au):
        n = sqrt(1.3271244004127942e20 / (au_m * a_au)**3)
        flux = 1378 / a_au**2
        temperature = (flux / (4 * sigma))**0.25
        x = radius_m * sqrt(n * rho * cp / (2 * conductivity))
        b = 4 * sigma * temperature**3 * radius_m / conductivity
        k = 2 - b  # c_1 on p. 1729
        c2 = 2 * x**2 * (x*sinh(2*x) + x*sin(2*x) + cos(2*x) - cosh(2*x))
        c3 = ((k*k*(1+2*x*x) + 4*x**4) * cosh(2*x)
              + (k*k*(-1+2*x*x) - 4*x**4) * cos(2*x)
              - 2*k*x*(k+2*x*x) * sinh(2*x) - 2*k*x*(k-2*x*x) * sin(2*x))
        # In eq. 13 the phase sine cancels the length of the (C1,C2) vector.
        gamma = b * c2 / c3
        speed = 2/n * flux/(6*c*rho*radius_m) * gamma * (2/3) * 0.75
        return au_m / speed / (365.25 * 86400e6)

    return quad(inverse_rate, 1, 1.52)[0]


if __name__ == "__main__":
    results = {}
    for label, constants in [("table_1", ()), ("native_constants", (149597870700., 299792458., 5.670374419e-8))]:
        opt = minimize_scalar(time_myr, args=constants, method="bounded", bounds=(3, 10))
        if not opt.success:
            raise RuntimeError(opt.message)
        results[label] = dict(local_minimum_radius_m=opt.x, minimum_Myr=opt.fun,
                              at_6_m_Myr=time_myr(6, *constants))
    print(json.dumps(results, indent=2, allow_nan=False))
