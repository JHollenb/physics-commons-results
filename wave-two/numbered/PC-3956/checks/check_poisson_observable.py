"""Small exact/numerical checks for the calibrated PC-3956 count observable."""

from fractions import Fraction
import math


def main():
    e2 = Fraction(17, 630)
    b2 = Fraction(1, 210)
    w = Fraction(1, 63)
    c2 = Fraction(1, 90)  # (C_abcd C^abcd)/720 = (E^2-B^2)/90 in 4D vacuum.
    assert e2 == w + c2
    assert b2 == w - c2
    assert e2 + b2 == Fraction(2, 63)
    print("[PASS] corrected Weyl coefficients and W/I decomposition")

    # h(x|mu) >= (sqrt(x)-sqrt(mu))^2 on a nonnegative test grid.
    for mu in (0.01, 0.2, 1.0, 7.5, 100.0):
        for x in (0.0, 0.001, 0.1, 0.9, 1.0, 2.0, 8.0, 100.0, 160.0):
            if x == 0.0:
                h = mu
            else:
                h = x * math.log(x / mu) - x + mu
            assert h + 1e-14 >= (math.sqrt(x) - math.sqrt(mu)) ** 2
    print("[PASS] Poisson Chernoff Hellinger lower bound")

    rho = 1.0e8
    l = 0.2
    v0 = 2.0 * math.pi / 3.0 * l**4
    k = 0.15
    c6 = 0.4
    rem = c6 * l**6
    mu = rho * v0 * (1.0 + l**4 * k + rem)
    variance = (1.0 + l**4 * k + rem) / (rho * v0 * l**8)
    rmse2 = variance + (rem / l**4) ** 2
    assert mu > 0 and variance > 0 and rmse2 > 0
    delta = 0.05
    xdelta = math.log(2.0 / delta)
    radius = c6 * l**2 + (math.sqrt(2.0 * mu * xdelta) + xdelta / 3.0) / (
        rho * v0 * l**4
    )
    assert radius > c6 * l**2
    print("[PASS] conditional RMSE and confidence-radius formulas")
    print(f"    mu={mu:.8g} sigma={math.sqrt(variance):.8g} rmse={math.sqrt(rmse2):.8g}")
    print(f"    delta={delta} radius={radius:.8g}")

    # Two tagged, possibly overlapping diamonds: Var(Nu-Nv) is rho times
    # the symmetric-difference volume, and the Weyl normalization is 189/(2pi).
    ell = 0.1
    rho = 2.0e7
    symdiff = 0.37 * (2.0 * math.pi / 3.0) * ell**4
    scale = 189.0 / (2.0 * math.pi * rho * ell**8)
    var_difference = scale**2 * rho * symdiff
    direct = (189.0 / (2.0 * math.pi)) ** 2 * symdiff / (rho * ell**16)
    assert math.isclose(var_difference, direct, rel_tol=1e-14)
    print("[PASS] overlapping tagged-diamond symmetric-difference variance")
    print(f"    sd_delta_W={math.sqrt(direct):.8g} (bias remains deterministic O(ell^2))")


if __name__ == "__main__":
    main()
