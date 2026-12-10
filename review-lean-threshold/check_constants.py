"""Independent bounds using rational intervals and explicit series tails."""
import json
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path


def directed(x, places, upward=False):
    scaled = x * 10**places
    n, remainder = divmod(scaled.numerator, scaled.denominator)
    return n + int(upward and remainder != 0)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    @classmethod
    def box(cls, lo, hi=None):
        lo, hi = Q(lo), Q(lo if hi is None else hi)
        assert lo <= hi
        scale = 10**70
        return cls(Q(directed(lo, 70), scale),
                   Q(directed(hi, 70, upward=True), scale))

    def __add__(self, other):
        return I(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return I(min(products), max(products))

    def __truediv__(self, other):
        assert other.lo > 0
        return self * I(1 / other.hi, 1 / other.lo)


I = Interval.box
ONE = I(1)


def exp_at(x):
    # Terms after x^41/41! have successive ratios at most x/42.
    assert 0 <= x <= 1
    term = total = Q(1)
    for k in range(1, 41):
        term *= x / k
        total += term
    return I(total, total + (term * x / 41) / (1 - x / 42))


def exp(x):
    return I(exp_at(x.lo).lo, exp_at(x.hi).hi)


def log_unit(x):
    # 2 atanh(t), t=(x-1)/(x+1); bound the tail by a geometric series.
    assert 1 <= x <= 2
    t = (x - 1) / (x + 1)
    power = t
    total = Q(0)
    for j in range(40):
        total += 2 * power / (2 * j + 1)
        power *= t * t
    return I(total, total + 2 * power / (81 * (1 - t * t)))


LOG2 = log_unit(Q(2))


def log_at(x):
    assert x > 0
    shift = 0
    while x < 1:
        x *= 2
        shift -= 1
    while x > 2:
        x /= 2
        shift += 1
    return log_unit(x) + I(shift) * LOG2


def log(x):
    return I(log_at(x.lo).lo, log_at(x.hi).hi)


def square(x):
    assert x.lo >= 0
    return x * x


def f(x):
    assert 0 <= x.lo and x.hi < Q("0.5")
    return -log(ONE - square(exp(x) - ONE) / I(2))


def h(x):
    a = f(x)
    b = f(I(2) * x + a)
    return I(4) * a + I(2) * b + f(I(4) * x + I(2) * a + b)


def show(label, x, places=15):
    def format_endpoint(value, upward):
        n = directed(value, places, upward)
        whole, tail = divmod(abs(n), 10**places)
        return f"{'-' if n < 0 else ''}{whole}.{tail:0{places}d}"

    print(f"{label}: [{format_endpoint(x.lo, False)}, {format_endpoint(x.hi, True)}]")


def scalar(seed, steps):
    """Check all early dyadic scales as well as a quadratic tail."""
    x = I(seed)
    early = []
    for j in range(steps + 1):
        show(f"H^{j}({seed})", x)
        if x.hi <= Q("0.031"):
            c = -log(I(16) * x) / I(2**j)
            assert all(bound.lo > c.hi for bound in early)
            show(f"K=16 tail coefficient at j={j}", c)
            if j == steps:
                # F(u) >= u^2/2 gives H(x) >= 14*x^2. Together with
                # H(x) <= 16*x^2 this bounds the gain from later steps.
                upper = c + log(I(Q(16, 14))) / I(2**j)
                show("K=16 tail coefficient supremum", I(c.lo, upper.hi), 9)
        early.append(-log(I(2) * x) / I(2**j))
        if j < steps:
            x = h(x)


def l2(r):
    return log(ONE + square(r))


def g(x, r):
    v = (ONE + square(r)) * exp(x) - ONE
    return -log(ONE - square(v))


def cap(x):
    return I(min(1, x.lo), min(1, x.hi))


def ff(x, y, z, r0, r1, r2, r3, r4, charge):
    """Tight FF map at nonnegative inputs (where G's lower clamp is idle)."""
    a = g(z, r2)
    gy = g(y, r1)
    u = I(2) * z + a + I(2) * l2(r3)
    rb = cap(I(2) * square(r2) * exp(gy))
    b = g(u, rb)
    rc2 = cap(I(2) * square(r3) * exp(gy))
    v = I(2) * u + b + I(2) * l2(rc2)
    gx = g(x, r0)
    rd = cap(I(2) * square(r1) * exp(gx))
    d = g(I(2) * y + gy + I(2) * l2(r4), rd)
    rc = cap(I(2) * square(rb) * exp(d))
    return I(4) * a + I(2) * b + g(v, rc) + I(8) * log(ONE + charge)


def directional_step(x, y, z):
    a = f(I(4) * x + I(2) * y + z)
    b = f(I(4) * y + I(2) * z + a)
    c = f(I(4) * z + I(2) * a + b)
    return a, b, c


def check_paper_orbits():
    for seed, steps in ((Q("0.031"), 1), (Q("0.050"), 2)):
        zero = I(0)
        vertices = [(I(seed / 4), zero, zero), (zero, I(seed / 2), zero),
                    (zero, zero, I(seed))]
        # The origin maps to itself exactly.
        for j in range(1, steps + 1):
            vertices = [directional_step(*v) for v in vertices]
            if j < steps:
                worst = max((I(4) * a + I(2) * b + c for a, b, c in vertices),
                            key=lambda interval: interval.hi)
                assert worst.hi <= Q("0.044267520")
                show(f"paper seed {seed}: intermediate telescope", worst)
        worst = max((component for v in vertices for component in v),
                    key=lambda interval: interval.hi)
        assert worst.hi <= Q("0.010")
        show(f"paper seed {seed}: final component maximum", worst)
    assert (exp(I("0.050")) - ONE).hi < Q(1, 19)


def check():
    s = Q("0.05542")
    q = Q("0.99999")
    assert s * q == Q("0.0554194458")
    hs = h(I(s))
    assert hs.hi <= s * q
    show("H(0.05542)", hs)
    show("H(0.05542)/0.05542", hs / I(s))
    show("H(0.05543)/0.05543", h(I("0.05543")) / I("0.05543"))
    left, right = Q("0.05542082"), Q("0.05542084")
    assert h(I(left)).hi < left and h(I(right)).lo > right
    show("positive fixed point", I(left, right), 8)
    show("-log(0.99999)", -log(I(q)))
    direct_ratio = h(I("0.055")) / I("0.055")
    assert direct_ratio.hi < Q("0.9903")
    show("H(0.055)/0.055", direct_ratio)
    show("direct -log(0.9903)", -log(I("0.9903")))

    orbit = list(map(Q, ("0.055", "0.054460972", "0.053247086", "0.050576696",
                         "0.045003336", "0.034640072", "0.019518793")))
    r = Q("0.982")
    for k, (before, after) in enumerate(zip(orbit, orbit[1:])):
        result = h(I(before))
        assert result.hi <= after and 2 * before <= r**(2**k)
        show(f"H(orbit[{k}])", result)
    assert orbit[-1] < Q("0.0195188") < Q("0.031")
    assert 16 * Q("0.0195188") < r**64
    show("16*0.0195188", I(16 * Q("0.0195188")))
    show("0.982^64", I(r**64))
    show("tail margin for rounded 0.0195188", I(r**64 - 16 * Q("0.0195188")))
    c = -log(I(r))
    assert c.lo > Q("0.018")
    show("-log(0.982)", c)
    scalar("0.055", 10)
    scalar("0.050", 7)
    scalar("0.031", 6)
    paper = log(I(Q(500, 147)))
    show("paper 0.050 coefficient", paper / I(4))
    show("paper 0.031 coefficient", paper / I(2))
    check_paper_orbits()

    # Archived input ceilings are taken as given; upstream bounds are not recomputed.
    root = Path(__file__).resolve().parents[1]
    archive = root / "band-grid-2/points-final.log"
    betas = ("9/5", "37/20")
    with archive.open() as stream:
        rows = [json.loads(line) for line in stream
                if any(line.startswith(f'{{"beta": "{beta}"') for beta in betas)]
    show("28*0.0500^2+8*0.00185", I(28 * Q("0.0500")**2 + 8 * Q("0.00185")))
    for beta in betas:
        row = next(row for row in rows if row["beta"] == beta)
        x, y, z = map(I, row["x_y_z_upper"])
        inputs = list(map(I, (*row["r_upper"], row["R2_upper"])))
        result = ff(x, y, z, *inputs)
        show(f"FF from archived ceilings beta={beta}", result)
        if beta == "37/20":
            zero_charge = ff(x, y, z, *inputs[:-1], I(0))
            reduced_z = ff(x, y, I("0.034"), *inputs)
            assert zero_charge.lo > s and reduced_z.hi < s
            show("FF with archived ceilings and R2=0", zero_charge)
            show("FF with z ceiling set to 0.034", reduced_z)
        else:
            assert result.hi < Q("0.050")
    assert result.lo > s


if __name__ == "__main__":
    check()
