# SPDX-License-Identifier: MIT
"""Native bounded fitting interfaces; reference optima and exact ABI agreement."""
import ctypes as C
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import numpy as np
from scipy import stats
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import Scifort, FitResult
from test_multivariate_t import run
ROOT=Path(__file__).resolve().parents[3]
FIXTURES = {
    'normal': {'params': [0.0, 1.0], 'lower': [-1.0, 0.05], 'upper': [2.0, 2.0]},
    'exponential': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'logistic': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'laplace': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'cauchy': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'rayleigh': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'halfnorm': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'halfcauchy': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'halflogistic': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'gumbel_r': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'gumbel_l': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'uniform': {'params': [0.0, 1.0], 'lower': [0.0, 0.9], 'upper': [0.0, 1.8]},
    'weibull': {'params': [1.5, 0.0, 1.0], 'lower': [1.5, 0.0, 0.4], 'upper': [1.5, 0.0, 1.8]},
    'lognormal': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'gamma': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'beta': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [1.2, 2.0, 0.0, 1.0], 'upper': [3.0, 4.0, 0.0, 1.0]},
    'invgamma': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'betaprime': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.4], 'upper': [2.0, 3.0, 0.0, 1.8]},
    'burr': {'params': [1.5, 2.0, 0.0, 1.0], 'lower': [1.5, 2.0, 0.0, 0.4], 'upper': [1.5, 2.0, 0.0, 1.8]},
    'burr12': {'params': [1.5, 2.0, 0.0, 1.0], 'lower': [1.5, 2.0, 0.0, 0.4], 'upper': [1.5, 2.0, 0.0, 1.8]},
    'chi2': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    't': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'pareto': {'params': [2.0, -1.0, 0.5], 'lower': [2.0, -1.0, 0.4], 'upper': [2.0, -1.0, 0.8]},
    'f': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.4], 'upper': [2.0, 3.0, 0.0, 1.8]},
    'powerlaw': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'triang': {'params': [0.4, 0.0, 1.0], 'lower': [0.4, 0.0, 0.4], 'upper': [0.4, 0.0, 1.8]},
    'genpareto': {'params': [0.3, 0.0, 1.0], 'lower': [0.3, 0.0, 0.4], 'upper': [0.3, 0.0, 1.8]},
    'arcsine': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'lomax': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'chi': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'maxwell': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'cosine': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'semicircular': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'anglit': {'params': [0.0, 2.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'moyal': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'hypsecant': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'invgauss': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'levy': {'params': [0.0, 1.0], 'lower': [0.0, 0.4], 'upper': [0.0, 1.8]},
    'loglaplace': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'bradford': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'truncexpon': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'fisk': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'dweibull': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'alpha': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'fatiguelife': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'genlogistic': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'gennorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'nakagami': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'powernorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'loggamma': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.4], 'upper': [2.0, 0.0, 1.8]},
    'wald': {'params': [0.0, 1.0], 'lower': [0.0, 0.8], 'upper': [0.0, 1.2]},
    'gompertz': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'invweibull': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'genhalflogistic': {'params': [0.5, 0.0, 1.0], 'lower': [0.5, 0.0, 0.8], 'upper': [0.5, 0.0, 1.2]},
    'exponpow': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'exponweib': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.8], 'upper': [2.0, 3.0, 0.0, 1.2]},
    'powerlognorm': {'params': [2.0, 1.0, 0.0, 1.0], 'lower': [2.0, 1.0, 0.0, 0.8], 'upper': [2.0, 1.0, 0.0, 1.2]},
    'levy_l': {'params': [1.0, 1.0], 'lower': [1.0, 0.8], 'upper': [1.0, 1.2]},
    'weibull_max': {'params': [2.0, 1.0, 1.0], 'lower': [2.0, 1.0, 0.8], 'upper': [2.0, 1.0, 1.2]},
    'rdist': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'skewcauchy': {'params': [0.3, 0.0, 1.0], 'lower': [0.3, 0.0, 0.8], 'upper': [0.3, 0.0, 1.2]},
    'dgamma': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'laplace_asymmetric': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'truncnorm': {'params': [-1.0, 2.0, 0.0, 1.0], 'lower': [-1.0, 2.0, 0.0, 0.8], 'upper': [-1.0, 2.0, 0.0, 1.2]},
    'loguniform': {'params': [0.05, 2.0, 0.0, 1.0], 'lower': [0.05, 2.0, 0.0, 0.8], 'upper': [0.05, 2.0, 0.0, 1.2]},
    'foldnorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'foldcauchy': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'recipinvgauss': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'truncpareto': {'params': [2.0, 4.0, -1.0, 0.5], 'lower': [2.0, 4.0, -1.0, 0.4], 'upper': [2.0, 4.0, -1.0, 0.6]},
    'exponnorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'johnsonsb': {'params': [0.3, 1.0, 0.0, 1.0], 'lower': [0.3, 1.0, 0.0, 0.8], 'upper': [0.3, 1.0, 0.0, 1.2]},
    'johnsonsu': {'params': [0.3, 1.0, 0.0, 1.0], 'lower': [0.3, 1.0, 0.0, 0.8], 'upper': [0.3, 1.0, 0.0, 1.2]},
    'trapezoid': {'params': [0.2, 0.7, 0.0, 1.0], 'lower': [0.2, 0.7, 0.0, 0.8], 'upper': [0.2, 0.7, 0.0, 1.2]},
    'mielke': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.8], 'upper': [2.0, 3.0, 0.0, 1.2]},
    'gibrat': {'params': [0.0, 1.0], 'lower': [0.0, 0.8], 'upper': [0.0, 1.2]},
    'wrapcauchy': {'params': [0.4, 0.0, 1.0], 'lower': [0.4, 0.0, 0.8], 'upper': [0.4, 0.0, 1.2]},
    'genextreme': {'params': [0.2, 0.0, 1.0], 'lower': [0.2, 0.0, 0.8], 'upper': [0.2, 0.0, 1.2]},
    'kappa3': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'kappa4': {'params': [0.5, 0.2, 0.0, 1.0], 'lower': [0.5, 0.2, 0.0, 0.8], 'upper': [0.5, 0.2, 0.0, 1.2]},
    'truncweibull_min': {'params': [2.0, 0.05, 2.0, 0.0, 1.0], 'lower': [2.0, 0.05, 2.0, 0.0, 0.8], 'upper': [2.0, 0.05, 2.0, 0.0, 1.2]},
    'gengamma': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.8], 'upper': [2.0, 3.0, 0.0, 1.2]},
    'halfgennorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'argus': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'erlang': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'crystalball': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.8], 'upper': [2.0, 3.0, 0.0, 1.2]},
    'jf_skew_t': {'params': [2.0, 3.0, 0.0, 1.0], 'lower': [2.0, 3.0, 0.0, 0.8], 'upper': [2.0, 3.0, 0.0, 1.2]},
    'pearson3': {'params': [0.3, 0.0, 1.0], 'lower': [0.3, 0.0, 0.8], 'upper': [0.3, 0.0, 1.2]},
    'rel_breitwigner': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'genexpon': {'params': [1.0, 2.0, 1.0, 0.0, 1.0], 'lower': [1.0, 2.0, 1.0, 0.0, 0.8], 'upper': [1.0, 2.0, 1.0, 0.0, 1.2]},
    'skewnorm': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'tukeylambda': {'params': [0.2, 0.0, 1.0], 'lower': [0.2, 0.0, 0.8], 'upper': [0.2, 0.0, 1.2]},
    'rice': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'dpareto_lognorm': {'params': [0.0, 1.0, 2.0, 3.0, 0.0, 1.0], 'lower': [0.0, 1.0, 2.0, 3.0, 0.0, 0.8], 'upper': [0.0, 1.0, 2.0, 3.0, 0.0, 1.2]},
    'vonmises': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'vonmises_line': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'kstwobign': {'params': [0.0, 1.0], 'lower': [0.0, 0.8], 'upper': [0.0, 1.2]},
    'irwinhall': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'ksone': {'params': [2.0, 0.0, 1.0], 'lower': [2.0, 0.0, 0.8], 'upper': [2.0, 0.0, 1.2]},
    'kstwo': {'params': [2.0, -0.5, 2.0], 'lower': [2.0, -0.5, 1.6], 'upper': [2.0, -0.5, 2.4]},
    'levy_stable': {'params': [1.5, 0.3, 0.0, 1.0], 'lower': [1.5, 0.3, 0.0, 0.8], 'upper': [1.5, 0.3, 0.0, 1.2]},
    'studentized_range': {'params': [3.0, 10.0, 0.0, 1.0], 'lower': [3.0, 10.0, 0.0, 0.8], 'upper': [3.0, 10.0, 0.0, 1.2]},
    'ncx2': {'params': [3.0, 2.0, 0.0, 1.0], 'lower': [3.0, 2.0, 0.0, 0.8], 'upper': [3.0, 2.0, 0.0, 1.2]},
    'ncf': {'params': [4.0, 5.0, 1.0, 0.0, 1.0], 'lower': [4.0, 5.0, 1.0, 0.0, 0.8], 'upper': [4.0, 5.0, 1.0, 0.0, 1.2]},
    'geninvgauss': {'params': [0.5, 2.0, 0.0, 1.0], 'lower': [0.5, 2.0, 0.0, 0.8], 'upper': [0.5, 2.0, 0.0, 1.2]},
    'norminvgauss': {'params': [2.0, 0.3, 0.0, 1.0], 'lower': [2.0, 0.3, 0.0, 0.8], 'upper': [2.0, 0.3, 0.0, 1.2]},
    'genhyperbolic': {'params': [0.5, 2.0, 0.3, 0.0, 1.0], 'lower': [0.5, 2.0, 0.3, 0.0, 0.8], 'upper': [0.5, 2.0, 0.3, 0.0, 1.2]},
    'nct': {'params': [5.0, 1.0, 0.0, 1.0], 'lower': [5.0, 1.0, 0.0, 0.8], 'upper': [5.0, 1.0, 0.0, 1.2]},
    'gausshyper': {'params': [2.0, 3.0, 0.5, 0.4, 0.0, 1.0], 'lower': [2.0, 3.0, 0.5, 0.4, 0.0, 0.8], 'upper': [2.0, 3.0, 0.5, 0.4, 0.0, 1.2]},
    'landau': {'params': [0.0, 1.0], 'lower': [0.0, 0.8], 'upper': [0.0, 1.2]},
}


SHAPE_NAMES = {
    'weibull': ['c'],
    'lognormal': ['s'],
    'gamma': ['a'],
    'invgamma': ['a'],
    'beta': ['a', 'b'],
    'betaprime': ['a', 'b'],
    'burr': ['c', 'd'],
    'burr12': ['c', 'd'],
    'chi2': ['df'],
    't': ['df'],
    'pareto': ['b'],
    'f': ['dfn', 'dfd'],
    'powerlaw': ['a'],
    'triang': ['c'],
    'genpareto': ['c'],
    'lomax': ['c'],
    'chi': ['df'],
    'invgauss': ['mu_shape'],
    'loglaplace': ['c'],
    'bradford': ['c'],
    'truncexpon': ['b'],
    'fisk': ['c'],
    'dweibull': ['c'],
    'alpha': ['a'],
    'fatiguelife': ['c'],
    'genlogistic': ['c'],
    'gennorm': ['beta'],
    'nakagami': ['nu'],
    'powernorm': ['c'],
    'loggamma': ['c'],
    'gompertz': ['c'],
    'invweibull': ['c'],
    'genhalflogistic': ['c'],
    'exponpow': ['b'],
    'exponweib': ['a', 'c'],
    'powerlognorm': ['c', 's'],
    'weibull_max': ['c'],
    'rdist': ['c'],
    'skewcauchy': ['a'],
    'dgamma': ['a'],
    'laplace_asymmetric': ['kappa'],
    'truncnorm': ['a', 'b'],
    'loguniform': ['a', 'b'],
    'foldnorm': ['c'],
    'foldcauchy': ['c'],
    'recipinvgauss': ['mu_shape'],
    'truncpareto': ['b', 'c'],
    'exponnorm': ['k'],
    'johnsonsb': ['a', 'b'],
    'johnsonsu': ['a', 'b'],
    'trapezoid': ['c', 'd'],
    'mielke': ['k', 's'],
    'wrapcauchy': ['c'],
    'genextreme': ['c'],
    'kappa3': ['a'],
    'kappa4': ['h', 'k'],
    'truncweibull_min': ['c', 'a', 'b'],
    'gengamma': ['a', 'c'],
    'halfgennorm': ['beta'],
    'argus': ['chi'],
    'erlang': ['a'],
    'crystalball': ['beta', 'm'],
    'jf_skew_t': ['a', 'b'],
    'pearson3': ['skew'],
    'rel_breitwigner': ['rho'],
    'genexpon': ['a', 'b', 'c'],
    'skewnorm': ['a'],
    'tukeylambda': ['lam'],
    'rice': ['b'],
    'dpareto_lognorm': ['u', 's', 'a', 'b'],
    'vonmises': ['kappa'],
    'vonmises_line': ['kappa'],
    'irwinhall': ['n'],
    'ksone': ['n'],
    'kstwo': ['n'],
    'levy_stable': ['alpha', 'beta'],
    'studentized_range': ['k', 'df'],
    'ncx2': ['df', 'nc'],
    'ncf': ['dfn', 'dfd', 'nc'],
    'geninvgauss': ['p', 'b'],
    'norminvgauss': ['a', 'b'],
    'genhyperbolic': ['p', 'a', 'b'],
    'nct': ['df', 'nc'],
    'gausshyper': ['a', 'b', 'c', 'z'],
}


class FittingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not shutil.which('gfortran'):raise unittest.SkipTest('gfortran required')
        cls.builds=[]
        for checked in (True,False):
            path,meta=build(checked=checked)
            cls.builds.append((path,meta,Scifort(path,dll_directories=meta['dll_directories'])))

    def test_fixed_parameters_and_censored_objectives(self):
        for _,_,api in self.builds:
            for family,f in FIXTURES.items():
                p=np.array(f['params']);x=np.array([.2,.4,.7])
                kw=dict(lower=p,upper=p)
                ordinary=getattr(api.fit,family)(x,**kw)
                self.assertIsInstance(ordinary,FitResult)
                self.assertTrue(ordinary.success,family);self.assertEqual(ordinary.status,0)
                np.testing.assert_array_equal(ordinary.params,p)
                name={'normal':'norm','exponential':'expon','weibull':'weibull_min','lognormal':'lognorm'}.get(family,family)
                expected=-float(np.sum(getattr(stats,name).logpdf(x,*p[:-2],loc=p[-2],scale=p[-1])))
                np.testing.assert_allclose(ordinary.nllf,expected,rtol=3e-13,atol=3e-13)
                censored=getattr(api.fit,family+'_censored')(x,left=[.1],right=[.8],interval=[[.3,.5]],**kw)
                args={}
                names=SHAPE_NAMES.get(family,[])
                args.update(zip(names,p[:-2]));args.update(loc=p[-2],scale=p[-1])
                expected=getattr(api.censored,family+'_nnlf')(x,left=[.1],right=[.8],interval=[[.3,.5]],**args)
                self.assertTrue(np.isfinite(expected),family)
                self.assertTrue(censored.success,family)
                self.assertEqual(censored.nllf,expected)
                distribution=getattr(stats,name)(*p[:-2],loc=p[-2],scale=p[-1])
                independent=-(float(np.sum(distribution.logpdf(x)))+
                    float(distribution.logcdf(.1))+float(distribution.logsf(.8))+
                    float(np.log(distribution.cdf(.5)-distribution.cdf(.3))))
                self.assertTrue(np.isfinite(independent),family)
                np.testing.assert_allclose(censored.nllf,independent,rtol=2e-12,atol=2e-12)
                self.assertGreater(ordinary.evaluations,0);self.assertGreater(censored.evaluations,0)

    def test_native_c_and_c_cpp_clients(self):
        for path,meta,api in self.builds:
            with tempfile.TemporaryDirectory() as temporary:
                folder=Path(temporary);env=os.environ.copy()
                env['PATH']=str(path.parent)+os.pathsep+env.get('PATH','')
                flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
                exe=folder/'native.exe'
                run([meta['compiler_path'],*flags,'-I',path.parent,ROOT/'test/test_fit_c_api.f90',path,'-o',exe])
                run([exe],env=env)
                calls=[]
                for family,f in FIXTURES.items():
                    k=len(f['params'])
                    for i,v in enumerate(f['params']):calls.append(f'lo[{i}]=hi[{i}]=g[{i}]={v.hex()};')
                    for censored in (False,True):
                        method=family+('_censored' if censored else '')
                        expected=getattr(api.fit,method)([.2,.4,.7],lower=f['params'],upper=f['params'])
                        dims=f'3,0,0,0,{k}' if censored else f'3,{k}'
                        arrays='x,&dummy,&dummy2,&dummy3,&dummy4' if censored else 'x'
                        calls.extend((f'scifort_{family}_fit'+('_censored' if censored else '')+f'_f64({dims},{arrays},lo,hi,g,0,1000,1e-7,p,&nll,&it,&ev,&fs,&ok,&st);',
                            f'if(st || fs || !ok || !isfinite(nll) || fabs(nll-({expected.nllf.hex()}))>2e-12) return 1;'))
                client=folder/'client.c'
                client.write_text('#include "scifort.h"\n#include <math.h>\nint main(void) {\n'
                    'double x[3]={.2,.4,.7},lo[6],hi[6],g[6],p[6],nll,dummy=0,dummy2=0,dummy3=0,dummy4=0;\n'
                    'int it,ev,fs,ok,st;\n'+'\n'.join(calls)+'\nreturn 0;\n}\n',encoding='ascii')
                for compiler,standard in (('gcc','c11'),('g++','c++17')):
                    if not shutil.which(compiler):continue
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',client,path,'-o',exe])
                    run([exe],env=env)

    def test_reference_optima_and_convergence_limit(self):
        x=np.array([.2,.3,.4,.55,.7,.8,.9,1.])
        for _,_,api in self.builds:
            result=api.fit.normal(x,lower=[-1.,.01],upper=[2.,2.],tolerance=1e-9)
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.params,[x.mean(),x.std()],rtol=2e-7,atol=2e-8)
            result=api.fit.exponential(x,lower=[0.,.01],upper=[0.,2.],tolerance=1e-9)
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.params,[0.,x.mean()],rtol=2e-7,atol=2e-8)
            # Right-censored exponential scale = total exposure / exact count.
            result=api.fit.exponential_censored(x,lower=[0.,.01],upper=[0.,3.],right=[1.2,1.5],tolerance=1e-9)
            self.assertTrue(result.success)
            np.testing.assert_allclose(result.params,[0.,(x.sum()+2.7)/len(x)],rtol=2e-7,atol=2e-8)
            failed=api.fit.normal(x,lower=[-10.,.01],upper=[10.,10.],guess=[-9.,9.],max_iter=1)
            self.assertFalse(failed.success);self.assertEqual(failed.status,1)
            self.assertEqual(failed.iterations,1);self.assertTrue(np.isfinite(failed.nllf))
            self.assertGreater(failed.evaluations,0)

    def test_invalid_shapes_inputs_and_family_constraints(self):
        for _,_,api in self.builds:
            for family,f in FIXTURES.items():
                for censored in (False,True):
                    method=family+('_censored' if censored else '')
                    fn=getattr(api.fit,method);kw=dict(lower=f['lower'],upper=f['upper'])
                    for key in ('lower','upper','guess'):
                        for bad in ([],[1.],[[1.]],1.,[1j],['x']):
                            with self.assertRaises((ValueError,TypeError)):fn([.2],**dict(kw,**{key:bad}))
                    for key,bad in (('max_iter',0),('max_iter',-1),('tolerance',0.),
                                    ('tolerance',np.nan),('tolerance',np.inf)):
                        with self.assertRaises(ValueError):fn([.2],**dict(kw,**{key:bad}))
                    for bad in ([],[np.nan],[np.inf],[-np.inf],[[.2]],.2,[1j]):
                        with self.assertRaises((ValueError,TypeError)):fn(bad,**kw)
                    with self.assertRaises(ValueError):fn([.2],lower=f['upper'],upper=f['lower'])
                    with self.assertRaises(ValueError):fn([.2],**kw,guess=[np.nan]*len(f['params']))
                    for key in ('lower','upper','guess'):
                        for bad in (np.nan,np.inf,-np.inf):
                            with self.assertRaises(ValueError):
                                fn([.2],**dict(kw,**{key:[bad]*len(f['params'])}))
            for family in ('lognormal','gamma'):
                with self.assertRaises(ValueError):getattr(api.fit,family+'_censored')([.2,.4],lower=[1.,-.1,.5],upper=[2.,.1,2.])
            with self.assertRaises(ValueError):api.fit.beta_censored([.2],lower=[1.,1.,0.,1.],upper=[2.,2.,0.,2.])
            with self.assertRaises(ValueError):api.fit.beta_censored([0.],lower=[1.,1.,0.,1.],upper=[2.,2.,0.,1.])
            with self.assertRaises(ValueError):api.fit.normal_censored([.2],lower=[-1.,.1],upper=[1.,2.],interval=[[2.,1.]])

    def test_aliases_empty_groups_ignored_guess_and_owned_results(self):
        for _,_,api in self.builds:
            for family,f in FIXTURES.items():
                p=np.array(f['params']);p.flags.writeable=False
                x=np.repeat([.2,.4,.7],2)[::2];x.flags.writeable=False
                ordinary=getattr(api.fit,family)(x,lower=p,upper=p,guess=p)
                censored=getattr(api.fit,family+'_censored')(x,lower=p,upper=p,interval=[])
                np.testing.assert_array_equal(ordinary.params,p)
                np.testing.assert_allclose(ordinary.nllf,censored.nllf,rtol=3e-13,atol=3e-13)
                self.assertFalse(np.shares_memory(ordinary.params,p))
                old=p.copy();ordinary.params[:]=99.;np.testing.assert_array_equal(p,old)
                low=getattr(api.fit_bridge,family)(x,p,p.copy(),np.full(len(p),np.nan),has_guess=0)
                self.assertEqual(low.status,0);self.assertEqual(low.outputs['fit_status'],0)
            p=[0.,1.]
            mixed=api.fit.normal_censored([.2],lower=p,upper=p,left=[.1],right=[.8])
            paired=api.fit.normal_censored(lower=p,upper=p,interval=[[.2,.2],[-np.inf,.1],[.8,np.inf]])
            self.assertEqual(mixed.nllf,paired.nllf)

    def test_no_finite_objective_and_raw_c_guards(self):
        for _,_,api in self.builds:
            result=api.fit.exponential([-1.],lower=[0.,1.],upper=[0.,1.])
            self.assertFalse(result.success);self.assertEqual(result.status,3)
            for family,f in FIXTURES.items():
                k=len(f['params']);p=np.array(f['params']);x=np.array([.2])
                g=p.copy();lo=p.copy();hi=p.copy();out=np.full(k,77.)
                for censored in (False,True):
                    native=family+'_fit'+('_censored' if censored else '')
                    fn=getattr(api.fit_bridge._library,'scifort_'+native+'_f64')
                    ndims=5 if censored else 2;narrays=8 if censored else 4
                    fn.argtypes=[C.c_int]*ndims+[C.c_void_p]*narrays+[C.c_int,C.c_int,C.c_double,C.c_void_p,C.POINTER(C.c_double)]+[C.POINTER(C.c_int)]*5
                    fn.restype=None
                    dummy=[np.zeros(1) for _ in range(4)]
                    arrays=[x]+dummy+[lo,hi,g] if censored else [x,lo,hi,g]
                    pointers=[a.ctypes.data for a in arrays]
                    dims=[1,0,0,0,k] if censored else [1,k]
                    for i in range(ndims):
                        bad=dims.copy();bad[i]=-1;out[:]=77.
                        nll=C.c_double(88.);ints=[C.c_int(99) for _ in range(5)]
                        fn(*bad,*pointers,0,1000,1e-7,out.ctypes.data,C.byref(nll),*[C.byref(v) for v in ints])
                        self.assertEqual(ints[-1].value,1)
                        np.testing.assert_array_equal(out,77.);self.assertEqual(nll.value,88.)
                        self.assertEqual([v.value for v in ints[:-1]],[99]*4)
                    low=getattr(api.fit_bridge,family+('_censored' if censored else ''))
                    args=([x,[],[],[],[]] if censored else [x])+[lo,hi,g]
                    result=low(*args,has_guess=2)
                    self.assertEqual(result.status,2)
                    self.assertTrue(np.all(np.isnan(result.outputs['params'])))
                    self.assertEqual(result.outputs['fit_status'],2)
                    # Correct ranks with the wrong family count reach the adapter guard.
                    wrong_args=([x,[],[],[],[]] if censored else [x])+[
                        np.zeros(k+1),np.ones(k+1),np.zeros(k+1)]
                    wrong=low(*wrong_args)
                    self.assertEqual(wrong.status,1)
                    self.assertTrue(np.all(np.isnan(wrong.outputs['params'])))
                    self.assertEqual(wrong.outputs['fit_status'],2)

    def test_specialist_domains_integer_projection_and_six_parameter_outputs(self):
        self.assertEqual(stats.levy_stable.parameterization,'S1')
        for _,_,api in self.builds:
            for family in ('irwinhall','ksone','kstwo'):
                p=np.array(FIXTURES[family]['params'])
                for suffix in ('','_censored'):
                    fn=getattr(api.fit,family+suffix)
                    lower=p.copy();upper=p.copy();lower[0]=2.1;upper[0]=4.9
                    guess=p.copy();guess[0]=3.1;projected=guess.copy();projected[0]=3.
                    a=fn([.2,.4,.7],lower=lower,upper=upper,guess=guess,max_iter=1)
                    b=fn([.2,.4,.7],lower=lower,upper=upper,guess=projected,max_iter=1)
                    np.testing.assert_array_equal(a.params,b.params)
                    self.assertIn(a.params[0],(3.,4.))
                    self.assertEqual(a.nllf,b.nllf)
                    lower[0]=upper[0]=2.5
                    with self.assertRaises(ValueError):fn([.2],lower=lower,upper=upper)
            for family in ('dpareto_lognorm','gausshyper'):
                p=np.array(FIXTURES[family]['params'])
                for suffix in ('','_censored'):
                    args=([np.array([.2,.4,.7]),[],[],[],[]]
                          if suffix else [np.array([.2,.4,.7])])
                    out=np.full(6,77.)
                    result=getattr(api.fit_bridge,family+suffix)(
                        *args,p,p.copy(),p.copy(),out={'params':out})
                    self.assertEqual(result.status,0)
                    self.assertEqual(result.outputs['fit_status'],0)
                    self.assertTrue(np.shares_memory(out,result.outputs['params']))
                    np.testing.assert_array_equal(out,p)
            # The native censored subset rejects these entirely unsupported boxes.
            invalid={'levy_stable':[.8,.3,0.,1.],
                     'studentized_range':[3.,500.,0.,1.],
                     'nct':[101.,0.,0.,1.],
                     'norminvgauss':[2.,1.9,0.,1.]}
            for family,p in invalid.items():
                result=getattr(api.fit,family+'_censored')([.2,.4,.7],lower=p,upper=p)
                self.assertFalse(result.success,family)
                self.assertEqual(result.status,3,family)
            # Censored von Mises uses the fixed affine branch, a SciFort extension.
            p=[2.,0.,1.]
            a=api.fit.vonmises_censored([.2,.4],lower=p,upper=p,right=[.8])
            b=api.fit.vonmises_line_censored([.2,.4],lower=p,upper=p,right=[.8])
            self.assertEqual(a.nllf,b.nllf)
            outside=api.fit.vonmises_censored([4.],lower=p,upper=p)
            self.assertFalse(outside.success);self.assertEqual(outside.status,3)

    def test_extended_family_constraints_and_five_parameter_outputs(self):
        invalid = {
            'truncnorm': [2., 1., 0., 1.],
            'loguniform': [2., 1., 0., 1.],
            'truncpareto': [2., .5, 0., 1.],
            'trapezoid': [.8, .2, 0., 1.],
            'truncweibull_min': [2., 2., 1., 0., 1.],
            'crystalball': [2., 1., 0., 1.],
            'gengamma': [2., 0., 0., 1.],
        }
        for _,_,api in self.builds:
            with self.assertRaises(ValueError):
                api.fit.gibrat_censored([.2,.4],lower=[-.1,.5],upper=[.1,2.])
            for family,p in invalid.items():
                for suffix in ('','_censored'):
                    result=getattr(api.fit,family+suffix)([.2,.4,.7],lower=p,upper=p)
                    self.assertFalse(result.success,(family,suffix))
                    self.assertEqual(result.status,3,(family,suffix))
            for family in ('truncweibull_min','genexpon'):
                p=np.array(FIXTURES[family]['params'])
                for suffix in ('','_censored'):
                    out=np.full(5,77.)
                    args=([np.array([.2,.4,.7]),[],[],[],[]]
                          if suffix else [np.array([.2,.4,.7])])
                    result=getattr(api.fit_bridge,family+suffix)(
                        *args,p,p.copy(),p.copy(),out={'params':out})
                    self.assertEqual(result.status,0)
                    self.assertEqual(result.outputs['fit_status'],0)
                    self.assertTrue(np.shares_memory(out,result.outputs['params']))
                    np.testing.assert_array_equal(out,p)

    def test_guess_clipping_and_caller_owned_outputs(self):
        for _,_,api in self.builds:
            kw=dict(lower=[-1.,.1],upper=[1.,2.],max_iter=1)
            outside=api.fit.normal([.2,.4,.7],guess=[-100.,100.],**kw)
            clipped=api.fit.normal([.2,.4,.7],guess=[-1.,2.],**kw)
            np.testing.assert_array_equal(outside.params,clipped.params)
            self.assertEqual(outside.nllf,clipped.nllf)
            self.assertEqual(outside.evaluations,clipped.evaluations)
            out=np.full(2,77.)
            result=api.fit_bridge.normal([.2,.4],[0.,1.],[0.,1.],[0.,0.],out={'params':out})
            self.assertEqual(result.status,0)
            self.assertTrue(np.shares_memory(out,result.outputs['params']))
            np.testing.assert_array_equal(out,[0.,1.])
            # A family count error is distinct from an optimizer invalid-input result.
            wrong=api.fit_bridge.gamma([.2],[0.,1.],[0.,1.],[0.,1.])
            self.assertEqual(wrong.status,1)
            self.assertTrue(np.all(np.isnan(wrong.outputs['params'])))
            with self.assertRaises(ValueError):
                api.fit_bridge.normal_censored([.2],[],[],[.3],[.4,.5],
                    [0.,1.],[0.,1.],[0.,1.])


if __name__=='__main__':unittest.main()
