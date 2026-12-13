"""Reproduce the finite boundary example in README.md using the standard library."""

import cmath
import math


ELL = 2.0
GAMMA = 3 * math.pi / 4
DELTA = math.pi / 8
RADIUS = math.pi / (2 * ELL)
SCHEDULE = (0, 1 / 4, 1 / 2, 5 / 6, 1)


def texture(x, y, inner_north):
    radius = math.hypot(x, y)
    if radius == 0:
        return (0.0, 0.0, 1.0 if inner_north else -1.0)
    if radius >= 2 * RADIUS:
        return (0.0, 0.0, 1.0)
    angle = math.pi - ELL * radius
    if inner_north and radius < RADIUS:
        angle = ELL * radius
    scale = math.sin(angle) / radius
    return (scale * x, scale * y, math.cos(angle))


def sample_net():
    hole = min(DELTA, RADIUS)
    vertices = [(hole * math.cos(j * math.pi / 3), hole * math.sin(j * math.pi / 3))
                for j in range(6)]
    points = set(vertices)
    count = math.ceil(2 * math.sqrt(2) * math.pi / DELTA)
    axis = [math.remainder(2 * math.pi * i / count, 2 * math.pi) for i in range(count)]
    for x in axis:
        for y in axis:
            radius = math.hypot(x, y)
            if radius == 0:
                points.add(vertices[0])
            elif radius < hole:
                points.add((hole * x / radius, hole * y / radius))
            else:
                points.add((x, y))
    return points


def propagator(direction, t):
    x, y, z = direction
    phase = cmath.exp(-1j * math.pi * t)
    diagonal = phase * math.cos(GAMMA * t)
    scale = -1j * phase * math.sin(GAMMA * t)
    return (diagonal + scale * z, scale * (x - 1j * y),
            scale * (x + 1j * y), diagonal - scale * z)


def spectral_norm(matrix):
    a, b, c, d = matrix
    first = abs(a) ** 2 + abs(c) ** 2
    second = abs(b) ** 2 + abs(d) ** 2
    coupling = a.conjugate() * b + c.conjugate() * d
    spread = math.hypot(first - second, 2 * abs(coupling))
    return math.sqrt((first + second + spread) / 2)


def largest_midpoint_error():
    worst = 0.0
    for x, y in sample_net():
        for t in SCHEDULE:
            left = propagator(texture(x, y, True), t)
            right = propagator(texture(x, y, False), t)
            copy = tuple((a + b) / 2 for a, b in zip(left, right))
            for matrix in (left, right):
                worst = max(worst, spectral_norm([u - v for u, v in zip(matrix, copy)]))
    return worst


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def spherical_area(a, b, c):
    bx, by, bz = b
    cx, cy, cz = c
    cross = (by * cz - bz * cy, bz * cx - bx * cz, bx * cy - by * cx)
    return 2 * math.atan2(dot(a, cross), 1 + dot(a, b) + dot(b, c) + dot(c, a))


def triangulated_degree(inner_north, size=64):
    axis = [-math.pi + 2 * math.pi * i / size for i in range(size)]
    field = [[texture(x, y, inner_north) for y in axis] for x in axis]
    total = 0.0
    for i in range(size):
        for j in range(size):
            right, above = (i + 1) % size, (j + 1) % size
            a, b, c, d = field[i][j], field[right][j], field[right][above], field[i][above]
            total += spherical_area(a, b, c) + spherical_area(a, c, d)
    return total / (4 * math.pi)


def main():
    error = largest_midpoint_error()
    critical = math.cos(math.pi / 8) * math.cos(math.pi / 4)
    degrees = [triangulated_degree(inner_north) for inner_north in (True, False)]
    assert math.isclose(error, critical, rel_tol=0, abs_tol=1e-12)
    assert abs(degrees[0]) < 1e-12 and abs(degrees[1] + 1) < 1e-12
    print(f"largest spectral midpoint error = {error:.15g}")
    print(f"analytical critical error       = {critical:.15g}")
    print(f"oriented texture degrees        = {degrees[0]:.12g}, {degrees[1]:.12g}")


if __name__ == "__main__":
    main()
