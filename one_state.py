from math import isqrt

UNIT = 10**32
DEN = 5827
NUM = 15827
STEPS = 64


class Box:
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        return Box(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return Box(self.lo-other.hi, self.hi-other.lo)

    def __mul__(self, other):
        products = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Box(min(products)//UNIT, -(-max(products)//UNIT))

    def scale(self, factor, divisor=1):
        assert divisor > 0
        low, high = self.lo*factor, self.hi*factor
        if factor < 0:
            low, high = high, low
        return Box(low//divisor, -(-high//divisor))

    def reciprocal(self):
        assert self.lo > 0
        return Box(UNIT**2//self.hi, -(-UNIT**2//self.lo))

    def power(self):
        assert self.lo > 0
        result = self*self
        root = self
        remainder = NUM-2*DEN
        for bit in range(110):
            root = Box(isqrt(root.lo*UNIT), isqrt(root.hi*UNIT)+1)
            digit, remainder = divmod(2*remainder, DEN)
            if digit:
                result = result*root
        return result*Box(min(UNIT, root.lo), max(UNIT, root.hi))


ZERO = Box(0, 0)


def step(index, start, slope, integrate):
    if index == 0:
        assert 2*UNIT < start.lo <= start.hi < 23*UNIT//10
        divisor, order, radius = 8, 90, 2
    else:
        assert index >= 8 and STEPS == 64
        assert 0 < start.lo <= start.hi < 23*UNIT//10
        speed = max(abs(slope.lo), abs(slope.hi))
        assert 16*index*speed+20*(index+4)*start.hi < 128*(index-4)*start.lo
        divisor, order, radius = STEPS, 42, 4
    error = 10000*UNIT//((radius-1)*radius**order)+1
    tail = Box(-error, error)
    values, slopes, powers = [start], [slope], [start.power()]
    inverse = start.reciprocal()
    mass = ZERO
    for degree in range(order):
        count = degree+1
        force = values[degree]-powers[degree]
        if index == 0:
            following = force.scale(1, divisor*(count+1))
        else:
            previous = values[degree-1]-powers[degree-1] if degree else ZERO
            following = (force.scale(index)+previous-slopes[degree].scale(count*divisor)).scale(1, divisor*index*count)
        slopes.append(following)
        values.append(slopes[degree].scale(1, divisor*count))
        if integrate:
            product = sum((values[pos]*powers[degree-pos] for pos in range(count)), ZERO)
            mass += product.scale(index, divisor**2*count)+product.scale(1, divisor**2*(count+1))
        if count < order:
            total = sum(((values[pos]*powers[count-pos]).scale((NUM+DEN)*pos-DEN*count)
                         for pos in range(1, count+1)), ZERO)
            powers.append((total*inverse).scale(1, DEN*count))
    return sum(values, tail), sum(slopes, tail), mass+tail


def shoot(start, stop, integrate):
    value, slope, mass = step(0, start, ZERO, integrate)
    for index in range(8, stop):
        value, slope, extra = step(index, value, slope, integrate)
        mass += extra
    return value, slope, mass


def verify():
    center = 22503916229167*10**19
    width = 10**21
    low, high = center-width, center+width
    value, slope, _ = shoot(Box(low, low), 864, False)
    assert 0 < value.lo <= value.hi < UNIT//100
    assert 10*max(abs(slope.lo), abs(slope.hi)) < 9*value.lo
    value, slope, _ = shoot(Box(high, high), 864, False)
    assert value.lo > 0 and 27*slope.hi < -28*value.hi
    _, _, mass = shoot(Box(low, high), 256, True)
    print('Radial integral lower (units 10^-12):', mass.lo*10**12//UNIT)
    assert mass.lo*100000 > 433082*UNIT
