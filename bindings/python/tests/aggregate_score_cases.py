# SPDX-License-Identifier: MIT
"""Reviewed sampling parameters reused for aggregate-score transport tests."""
from pathlib import Path
import json
import re
import numpy as np
from scipy import stats
from sampling_cases import CASES

ROOT = Path(__file__).resolve().parents[3]
ALIASES = {'normal': 'norm', 'exponential': 'expon', 'lognormal': 'lognorm',
           'weibull': 'weibull_min', 'geometric': 'geom', 'binomial': 'binom',
           'negative_binomial': 'nbinom'}


def score_cases():
    """Inspect declarations only; never infer or reproduce a score algorithm."""
    source = (ROOT/'src/score.f90').read_text(encoding='ascii')
    recipe = json.loads((ROOT/'bindings/cabi_config/forwarding/aggregate_scores.json').read_text())
    rows = []
    for entry in recipe['entries']:
        specific = entry.get('specific', entry['target'])
        signature = re.search(r'(?m)^    pure (?:recursive )?function '+specific+
                              r'\(([^)]*)\) result\(score\)\s*$', source)
        assert signature, specific
        body = source[signature.end():source.index('    end function '+specific, signature.end())]
        arguments = []
        for name in signature[1].split(','):
            name = name.strip()
            declaration = next(line for line in body.splitlines()
                               if re.search(r'::\s*'+name+r'\b', line))
            category = declaration.strip().split('(', 1)[0].split(',', 1)[0]
            assert category in ('real', 'integer'), (specific, declaration)
            arguments.append(dict(name=name, category=category,
                                  array=bool(re.search(r'::\s*'+name+r'\(:\)', declaration)),
                                  optional='optional' in declaration))
        family = entry['target'].removesuffix('_score')
        fixture = CASES[family]
        parameters = {name.removesuffix('_'): value for name, value in
                      zip(fixture['native_names'], fixture['parameters'].values())}
        if family == 'gausshyper':
            parameters['zshape'] = parameters.pop('z')
        assert set(parameters) == {a['name'] for a in arguments[1:]}, (family, parameters, arguments)
        for argument in arguments[1:]:
            if argument['category'] == 'integer':
                value = parameters[argument['name']]
                assert int(value) == value, (family, argument['name'])
                parameters[argument['name']] = int(value)
        distribution = getattr(stats, ALIASES.get(family, family), None)
        if distribution is None:
            assert family in ('poisson_binom', 'dpareto_lognorm'), family
            data = np.array([1., 2.] if family == 'poisson_binom' else [.23, .67])
        else:
            data = np.asarray(distribution.ppf([.25, .65], **fixture['parameters']))
        assert data.shape == (2,) and np.isfinite(data).all(), family
        if arguments[0]['category'] == 'integer':
            assert np.equal(data, np.floor(data)).all(), family
            data = data.astype(np.intc)
        extent = re.search(r'(?m)^\s*real\(dp\)\s*::\s*score\((.+)\)\s*$', body)
        assert extent, specific
        size = len(parameters['p']) if extent[1] == 'size(p)' else int(extent[1])
        rows.append(dict(name=entry['name'], target=entry['target'], family=family,
                         arguments=arguments, parameters=parameters, data=data, size=size))
    assert len(rows) == 151 and len({r['family'] for r in rows}) == 130
    return rows


def variant(row, mode):
    """Ordinary, empty, nonfinite, omitted-option and infinite observation calls."""
    data = row['data'].copy()
    parameters = dict(row['parameters'])
    if mode == 1:
        data = data[:0]
    elif mode == 2 and row['arguments'][0]['category'] == 'real':
        data = np.array([np.nan])
    elif mode == 3:
        argument = next(a for a in row['arguments'][1:] if a['category'] == 'real')
        value = parameters[argument['name']]
        parameters[argument['name']] = np.full_like(value, np.nan, dtype=float) if argument['array'] else np.nan
    elif mode == 4:
        parameters = {a['name']: parameters[a['name']] for a in row['arguments'][1:]
                      if not a['optional']}
    elif mode == 5 and row['arguments'][0]['category'] == 'real':
        data = np.array([np.inf, -np.inf])
    return data, parameters


def reference_source(rows, *, trace=False):
    """Emit a test-only explicit-shape reference calling public native functions."""
    total = sum(row['size'] for row in rows)
    def literal(value, argument):
        if argument['array']:
            kind = 'integer' if argument['category'] == 'integer' else 'real(dp)'
            scalar = dict(argument, array=False)
            return '['+kind+' :: '+','.join(literal(v, scalar) for v in value)+']'
        if argument['category'] == 'integer':
            return str(int(value))
        if np.isnan(value):
            return 'ieee_value(0.0_dp,ieee_quiet_nan)'
        if np.isinf(value):
            sign = 'positive' if value > 0 else 'negative'
            return 'ieee_value(0.0_dp,ieee_'+sign+'_inf)'
        return format(float(value), '.17e')+'_dp'
    lines = ['module aggregate_score_native_reference',
             'use iso_c_binding, only: c_int,c_double',
             'use ieee_arithmetic, only: ieee_value,ieee_quiet_nan,ieee_positive_inf,ieee_negative_inf',
             'use scifort_kinds, only: dp', 'use scifort_score',
             'use iso_fortran_env, only: output_unit',
             'implicit none', 'private', 'public :: aggregate_score_reference', 'contains',
             'subroutine aggregate_score_reference(mode,n,values,status) bind(c)',
             'integer(c_int), value, intent(in) :: mode !! selects a reviewed input regime, 0..5',
             'integer(c_int), value, intent(in) :: n !! total gradient component count',
             'real(c_double), intent(out) :: values(n) !! concatenated native gradients',
             'integer(c_int), intent(out) :: status !! zero success; one invalid regime or extent',
             'status=1', 'values=0.0_c_double', 'if (n/='+str(total)+') return',
             'select case(mode)']
    for mode in range(6):
        lines.append('case('+str(mode)+')')
        offset = 1
        for row in rows:
            data, parameters = variant(row, mode)
            arguments = [literal(data, row['arguments'][0])]
            arguments += [a['name']+'='+literal(parameters[a['name']], a)
                          for a in row['arguments'][1:] if a['name'] in parameters]
            if trace:
                lines += ["write(output_unit,*) 'reference', "+str(mode)+", ' "+row['name']+"'",
                          'flush(output_unit)']
            lines.append('values('+str(offset)+':'+str(offset+row['size']-1)+')='+row['target']+'( &')
            lines += ['    '+value+(', &' if i<len(arguments)-1 else ')')
                      for i, value in enumerate(arguments)]
            offset += row['size']
    lines += ['case default', 'return', 'end select', 'status=0',
              'end subroutine', 'end module']
    assert max(map(len, lines)) <= 132
    return '\n'.join(lines)+'\n', total
