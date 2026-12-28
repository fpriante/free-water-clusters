"""Compute lower and upper bounds on the energy using integer arithmetic."""

import json
from math import isqrt
from pathlib import Path

GRID = 10**10  # submitted integers per angstrom or quaternion unit
D = 10**32  # internal length grid
E = 10**18  # energy units per kJ/mol
OO_MIN = 23 * D // 10
SIGMA = 31589 * D // 10000
SIG6 = SIGMA**6
EPS = 774907916011882 * E // 10**15
HX = 7569503272636612 * D // 10**16
HZ = 585882276618295 * D // 10**15
MZ = 1546 * D // 10000
LOCAL = ((HX, HZ), (-HX, HZ), (0, MZ))
CHARGE = 1389354576 * 5564**2 * E // 10**14  # k q_H^2 multiplied by E
PAIRS = tuple(
    (a, b, CHARGE * D * ca * cb)
    for a, ca in enumerate((1, 1, -2))
    for b, cb in enumerate((1, 1, -2))
)
MAX_FILE = 2_000_000


def ceil_div(a, b):
    return -((-a) // b)


def distance2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2


def read_json(path):
    def bad(_):
        raise ValueError("only integer scalars are accepted")

    with Path(path).open("rb") as stream:
        raw = stream.read(MAX_FILE + 1)
    if len(raw) > MAX_FILE:
        raise ValueError("input exceeds 2 MB")
    return json.loads(raw.decode("ascii"), parse_float=bad, parse_constant=bad)


def validate(poses, n):
    if type(poses) is not list or len(poses) != n:
        raise ValueError(f"expected exactly {n} molecules")
    for row in poses:
        if type(row) is not list or len(row) != 7 or any(type(x) is not int for x in row):
            raise ValueError("expected seven integers per molecule")
        if any(abs(x) > 1000 * GRID for x in row[:3]):
            raise ValueError("position outside the coordinate box")
        norm2 = sum(a * a for a in row[3:])
        if not (GRID - 100) ** 2 <= norm2 <= (GRID + 100) ** 2:
            raise ValueError("bad quaternion norm")


def split(row, factor=1):
    """Use factor=1 for submitted coordinates. Interpolated coordinates can have an additional power-of-two denominator."""
    scale = D // (GRID * factor)
    if scale * GRID * factor != D:
        raise ValueError("subdivision limit")
    return tuple(x * scale for x in row[:3]), row[3:]


def charge_sites(o, q):
    # First and third columns of the rotation matrix before dividing by |q|^2.
    w, x, y, z = q
    t = w * w + x * x + y * y + z * z
    col_x = (t - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y))
    col_z = (2 * (x * z + w * y), 2 * (y * z - w * x), t - 2 * (x * x + y * y))
    return tuple(
        tuple(o[k] + (a * col_x[k] + b * col_z[k]) // t for k in range(3)) for a, b in LOCAL
    )


def energy(poses, factor=1):
    coords = [split(row, factor) for row in poses]
    sites = [charge_sites(o, q) for o, q in coords]
    lower = upper = 0
    for i, (oi, qi) in enumerate(coords):
        ci = sites[i]
        for j in range(i):
            d2 = distance2(oi, coords[j][0])
            if d2 < OO_MIN**2:
                raise ValueError("oxygen separation below 2.3 angstrom")
            d6 = d2**3
            num = 4 * EPS * SIG6 * (SIG6 - d6)
            den = d6 * d6
            lower += num // den
            upper += ceil_div(num, den)
            cj = sites[j]
            for a, b, num in PAIRS:
                # Rounding both positions down changes each displacement component
                # by less than one grid unit. Allow two units for the vector
                # and one more for rounding the distance down with isqrt.
                d = isqrt(distance2(ci[a], cj[b]))
                if d <= 2:
                    raise ValueError("invalid site separation")
                near, far = d - 2, d + 3
                if num < 0:
                    near, far = far, near
                lower += num // far
                upper += ceil_div(num, near)
    return lower, upper
