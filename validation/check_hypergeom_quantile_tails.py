# SPDX-License-Identifier: MIT
"""Verify discrete quantiles with exact combinatorial sums and binary64 probabilities."""
import argparse
from fractions import Fraction
from math import comb, nextafter
from pathlib import Path
import subprocess


def masses(population, successes, draws):
    lower = max(0, draws-(population-successes))
    upper = min(successes, draws)
    denominator = comb(population, draws)
    cumulative = []
    numerator = 0
    for k in range(lower, upper+1):
        numerator += comb(successes, k)*comb(population-successes, draws-k)
        cumulative.append(Fraction(numerator, denominator))
    assert cumulative[-1] == 1
    return lower, upper, cumulative


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    args = parser.parse_args()
    probabilities = [0., 1e-12, 1e-6, .01, .25, .5, .51, .75, .9, .99,
                     1.-1e-6, 1.-1e-10, nextafter(1., 0.), 1.]
    cases, expected = [], []
    for parameters in ((10000, 2500, 400), (40, 15, 12), (500, 120, 100),
                       (1000, 990, 500), (10, 0, 4), (10, 10, 4), (5, 3, 0)):
        lower, upper, cumulative = masses(*parameters)
        for probability in probabilities:
            exact = Fraction.from_float(probability)
            ppf = lower-1 if exact == 0 else upper if exact == 1 else next(
                k for k, value in enumerate(cumulative, lower) if value >= exact)
            isf = lower-1 if exact == 1 else upper if exact == 0 else next(
                k for k, value in enumerate(cumulative, lower) if value >= 1-exact)
            for loc in (-17.25, 0., 4.5):
                cases.append((*parameters, probability, loc))
                expected.append((ppf+loc, isf+loc))
    data='\n'.join(' '.join(format(value, '.17g') for value in case) for case in cases)+'\n'
    result=subprocess.run([str(args.executable.resolve())],input=data,capture_output=True,text=True,check=True)
    rows=result.stdout.splitlines()
    assert len(rows) == len(cases), (len(rows), len(cases))
    for case, wanted, row in zip(cases, expected, rows):
        actual=tuple(map(float,row.split()))
        assert actual == wanted, (case, actual, wanted)
    # Prove the reported regression with exact integers, independent of libm/SciPy.
    population, successes, draws = 10000, 2500, 400
    lower, _, cumulative = masses(population, successes, draws)
    p=Fraction.from_float(1.-1e-10)
    assert 1-cumulative[156-lower] > 1-p >= 1-cumulative[157-lower]
    print(f'PASS: {len(cases)} exact PPF/ISF pairs, including endpoints, extreme tails and shifts.')
    print('Exact combinatorial sums confirm the macOS stress PPF must be 157.')


if __name__ == '__main__':
    main()
