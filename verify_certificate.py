import json
import sys
from collections import defaultdict
from fractions import Fraction as Rat
from functools import cache
from math import factorial, lcm
from pathlib import Path

if not __debug__:
    sys.exit('Refusing optimized Python: assertions must be enabled')

import one_state

UNIT = 10**18
FOURIER = 10**12
TRIAL = 10**10
GRID = 512
GAMMA = Rat(5827, 5000)
PI = 3141592653589793238
ROOT3 = 1732050807568877293
REFERENCE = Rat(67, 100)
POWER = 935907165562121425
TWO = 1121476974368271452


def constants():
    def atan_sum(base, count):
        return sum(Rat((-1)**order, (2*order+1)*base**(2*order+1)) for order in range(count))
    assert PI < UNIT*(16*atan_sum(5, 16)-4*atan_sum(239, 5))
    assert PI+1 > UNIT*(16*atan_sum(5, 17)-4*atan_sum(239, 4))
    assert ROOT3**2 < 3*UNIT**2
    assert POWER**5000*100**827 < UNIT**5000*67**827
    assert TWO**5000 < 2**827*UNIT**5000 < (TWO+1)**5000


def read_data():
    data = json.loads(Path(__file__).with_name('potential.json').read_text())
    coeff = {}
    for first, second, value in data['fourier']:
        assert all(type(item) is int for item in (first, second, value))
        assert max(abs(first), abs(second)) <= 14 and value > 0
        assert (first, second) not in coeff
        coeff[first, second] = value
    for (first, second), value in coeff.items():
        assert coeff[-first, -second] == value
    modes = [tuple(mode) for mode in data['modes']]
    assert len(set(modes)) == len(modes)
    for first, second in modes:
        assert type(first) is type(second) is int
    trial = {}
    for row, col, vector in data['trial']:
        assert type(row) is type(col) is int and min(row, col) >= 0
        assert len(vector) == len(modes) and all(type(entry) is int for entry in vector)
        assert (row, col) not in trial
        trial[row, col] = vector
    return coeff, modes, trial


def accumulate(poly, left, right, value):
    for row in (left[0]+right[0], abs(left[0]-right[0])):
        for col in (left[1]+right[1], abs(left[1]-right[1])):
            poly[row, col] += value


def square(poly):
    result = defaultdict(int)
    for left, first in poly.items():
        for right, second in poly.items():
            accumulate(result, left, right, first*second)
    return result


@cache
def moment(degree):
    return Rat(0) if degree % 2 else Rat(1, 1-degree**2)


@cache
def weight(first, second, shift):
    def shifted(degree):
        if shift == 0:
            return moment(degree)
        if shift == 1:
            return (moment(degree+1)+moment(degree-1))/2
        return (moment(degree+2)+2*moment(degree)+moment(degree-2))/4
    return (shifted(first+second)+shifted(first-second))/2


def average_product(first, second):
    degree = max(max(index) for index in (*first, *second))
    scale = lcm(*(1-index**2 for index in range(0, 2*degree+1, 2)))*2
    gram = [[int(scale*weight(row, col, 0)) for col in range(degree+1)] for row in range(degree+1)]
    partial = defaultdict(int)
    for (row, col), value in first.items():
        for index, factor in enumerate(gram[row]):
            partial[index, col] += value*factor
    return Rat(sum(value*sum(partial[row, index]*factor for index, factor in enumerate(gram[col]))
                   for (row, col), value in second.items()), scale**2)


def numerator(coeff, modes, trial):
    matrix = [[coeff.get((first-other, second-next_col), 0) for other, next_col in modes]
              for first, second in modes]
    kinetic = [first**2+first*second+second**2 for first, second in modes]
    linear_x = [2*first+second for first, second in modes]
    linear_y = [first+2*second for first, second in modes]
    norm = defaultdict(int)
    energy = Rat(0)
    for left, vector in trial.items():
        action = [sum(entry*component for entry, component in zip(line, vector))-FOURIER*base*current
                  for line, base, current in zip(matrix, kinetic, vector)]
        for right, other in trial.items():
            if right > left:
                continue
            mult = 1 if left == right else 2
            products = [first*second for first, second in zip(vector, other)]
            dot = sum(products)
            accumulate(norm, left, right, mult*dot)
            horizontal, vertical = [[weight(start, end, shift) for shift in range(3)]
                                    for start, end in zip(left, right)]
            if horizontal[0] and vertical[0]:
                energy += mult*horizontal[0]*vertical[0]*Rat(sum(first*second for first, second in zip(action, other)), FOURIER)
            for linear, along, across in ((linear_x, horizontal, vertical), (linear_y, vertical, horizontal)):
                if along[1] and across[0]:
                    energy -= mult*along[1]*across[0]*sum(first*second for first, second in zip(linear, products))/2
            energy -= mult*dot*(horizontal[2]*vertical[0]+horizontal[1]*vertical[1]+horizontal[0]*vertical[2])/4
    scale = 4*TRIAL**2
    norm[0, 0] -= scale
    assert 10*sum(map(abs, norm.values())) <= scale
    squared = square(norm)
    moments = [1, average_product(norm, {(0, 0): 1})/scale,
               average_product(norm, norm)/scale**2, average_product(norm, squared)/(4*scale**3),
               average_product(squared, squared)/(16*scale**4)]
    exponent = GAMMA/(GAMMA-1)
    penalty = 1+exponent*moments[1]+exponent*(exponent-1)*moments[2]/2
    penalty += exponent*(exponent-1)*(exponent-2)*moments[3]/6+100*moments[4]
    bound = GAMMA*energy/TRIAL**2-(GAMMA-1)*REFERENCE*penalty
    assert bound > 0
    return bound*POWER/UNIT


def cosines():
    quarter = GRID//4
    table = []
    for index in range(quarter+1):
        angle = Rat(2*index*PI, GRID*UNIT)
        approx = sum((-1)**order*angle**(2*order)/factorial(2*order) for order in range(15))
        table.append(int(UNIT*approx))
    assert 2**30*UNIT < factorial(30)
    return [table[index] if index <= quarter else -table[2*quarter-index] if index <= 2*quarter
            else -table[index-2*quarter] if index <= 3*quarter else table[4*quarter-index]
            for index in range(GRID)]


def grid_values(coeff):
    cosine = cosines()
    frequencies = range(-14, 15)
    phases = [[(cosine[index*freq % GRID], cosine[(GRID//4-index*freq) % GRID])
               for freq in frequencies] for index in range(GRID)]
    for phase in phases:
        real = [0]*29
        imag = [0]*29
        for (first, second), value in coeff.items():
            horizontal, vertical = phase[first+14]
            real[second+14] += value*horizontal
            imag[second+14] += value*vertical
        for other in phases:
            yield sum(first*horizontal-second*vertical for first, second, (horizontal, vertical)
                      in zip(real, imag, other))//(UNIT*FOURIER)


def denominator(coeff):
    assert sum(coeff.values()) < 3*FOURIER
    for axis in (0, 1):
        assert sum(index[axis]**2*value for index, value in coeff.items()) < 7*FOURIER
    factors = {}
    for shift in range(-6, 3):
        base = Rat(TWO+1 if shift >= 0 else TWO, UNIT)**shift
        factors[shift] = -((-base*UNIT)//1)
    terms = []
    term = Rat(-1)
    for order in range(1, 21):
        term *= (order-GAMMA)/order
        terms.append(term*UNIT//1)
    total = 0
    for sample in grid_values(coeff):
        assert sample-100 > UNIT//50
        value = sample+100
        shift = (value-1).bit_length()-UNIT.bit_length()
        if (value << max(0, -shift)) > (UNIT << max(0, shift)):
            shift += 1
        reduced = -(-value >> shift) if shift >= 0 else value << -shift
        assert UNIT//2 <= reduced <= UNIT
        gap = UNIT-reduced
        loss = 0
        for term in reversed(terms):
            loss = (loss+term)*gap//UNIT
        total += value**2*factors[shift]*(UNIT-loss)
    assert Rat(27, 10)**25 > 10**10
    return Rat(total, GRID**2*UNIT**4)+Rat(4*216, 10**10-1)


def main():
    constants()
    coeff, modes, trial = read_data()
    lower = numerator(coeff, modes, trial)
    upper = denominator(coeff)
    ratio = lower*(GAMMA+1)*ROOT3/(2*(PI+1)*upper)
    print('gamma =', GAMMA)
    print('BZ mean lower (units 10^-12):', lower*10**12//1)
    print('cell mean upper (units 10^-12):', -((-upper*10**12)//1))
    print('ratio / L_cl lower (units 10^-12):', ratio*10**12//1)
    assert lower > Rat(3, 5) and ratio > Rat(10000063, 10000000)
    one_state.verify()
    print('L_one < L_cl < L_periodic_witness at gamma = 5827/5000')
    print('PASS')


if __name__ == '__main__':
    main()
