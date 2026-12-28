"""Check the energy with decimal arithmetic. Adapted from tests/test_checker.py in WaterClusterBench 1.0."""
from decimal import Decimal as F, localcontext
from water_energy import GRID


def decimal_reference(frame):
    """Rotate each site by quaternion conjugation and evaluate the energy at 70-digit precision."""

    def mul(p, q):
        a, b, c, d = p
        e, f, g, h = q
        return (
            a * e - b * f - c * g - d * h,
            a * f + b * e + c * h - d * g,
            a * g - b * h + c * e + d * f,
            a * h + b * g - c * f + d * e,
        )

    def dist(x, y):
        return sum((u - v) ** 2 for u, v in zip(x, y)).sqrt()

    with localcontext() as ctx:
        ctx.prec = 70
        total = F(0)
        charge = [F(".5564"), F(".5564"), F("-1.1128")]
        atoms = []
        for row in frame:
            o = [F(x) / GRID for x in row[:3]]
            q = list(map(F, row[3:]))
            norm = sum(x * x for x in q).sqrt()
            q = [x / norm for x in q]
            conj = [q[0], -q[1], -q[2], -q[3]]
            h = F(".7569503272636612")
            z = F(".585882276618295")
            sites = []
            for x, y in [(h, z), (-h, z), (F(0), F(".1546"))]:
                v = mul(mul(q, (0, x, 0, y)), conj)
                sites.append([a + b for a, b in zip(o, v[1:])])
            for u, prev in atoms:
                s6 = (F("3.1589") / dist(u, o)) ** 6
                total += F("3.099631664047528") * (s6 * s6 - s6)
                for q1, pos1 in zip(charge, prev):
                    for q2, pos2 in zip(charge, sites):
                        total += F("1389.354576") * q1 * q2 / dist(pos1, pos2)
            atoms.append((o, sites))
        return total


