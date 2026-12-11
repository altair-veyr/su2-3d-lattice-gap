"""Recompute the massless thermal log trace at u=t/2 in units t=1."""
from math import asinh, exp, fsum, hypot, log, log1p, pi, sin


def thermal_term(omega):
    return -3 * log1p(-exp(-omega / 2))


def continuum(lx, ly, cutoff):
    return fsum(
        thermal_term(2 * pi * hypot(i / lx, j / ly))
        for i in range(-cutoff, cutoff + 1)
        for j in range(-cutoff, cutoff + 1)
        if i or j
    )


def lattice(lx, ly, n):
    nx, ny = lx * n, ly * n
    sx = [(i, sin(pi * i / nx)) for i in range(-nx // 2, nx // 2)]
    sy = [(j, sin(pi * j / ny)) for j in range(-ny // 2, ny // 2)]
    return fsum(
        thermal_term(2 * n * asinh(hypot(x, y)))
        for i, x in sx
        for j, y in sy
        if i or j
    )


def main():
    print("Massless model, u=t/2, double precision")
    for lx, ly in ((1, 1), (2, 1), (2, 2)):
        limit = continuum(lx, ly, 64)
        print(f"{lx}x{ly}: continuum={limit:.14f}")
        print(f"  change from cutoff 32 to 64: {limit-continuum(lx, ly, 32):.2e}")
        previous_error = None
        for n in (64, 128, 256):
            value = lattice(lx, ly, n)
            error = value - limit
            order = "-" if previous_error is None else f"{log(previous_error/error, 2):.5f}"
            print(f"  N={n}: logQ={value:.14f}, error={error:.9e}, order={order}")
            previous_error = error


if __name__ == "__main__":
    main()
