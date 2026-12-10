# SPDX-License-Identifier: MIT
"""Python conventions above generated native quadrature transport."""
import operator
import numpy as np


class Integration:
    """One-dimensional sampled integration and fixed scalar-callback quadrature.

    Methods return ArrayResult, preserving native integer status codes. Sample
    axes and broadcasting are not implemented by this initial facade.
    """
    def __init__(self, raw, adaptive=None):
        self._raw = raw
        self._adaptive = adaptive

    @staticmethod
    def _coordinates(x):
        return () if x is None else x

    def trapezoid(self, y, x=None, *, dx=1., out=None):
        return self._raw.trapezoid(y,self._coordinates(x),dx=dx,out=out)

    def simpson(self, y, x=None, *, dx=1., out=None):
        return self._raw.simpson(y,self._coordinates(x),dx=dx,out=out)

    def romb(self, y, *, dx=1., out=None):
        return self._raw.romb(y,dx=dx,out=out)

    def _cumulative(self, method, y, x, dx, initial, out):
        sample = np.asarray(y)
        if sample.ndim != 1:
            raise ValueError('sample must be one-dimensional')
        has_initial = int(initial is not None)
        m = max(0,sample.size-1+has_initial)
        return getattr(self._raw,method)(y,self._coordinates(x),dx=dx,
            has_initial=has_initial,initial=0. if initial is None else initial,m=m,out=out)

    def cumulative_trapezoid(self, y, x=None, *, dx=1., initial=None, out=None):
        """Cumulative trapezoid; native initial is absent or zero."""
        return self._cumulative('cumulative_trapezoid',y,x,dx,initial,out)

    def cumulative_simpson(self, y, x=None, *, dx=1., initial=None, out=None):
        """Cumulative Simpson; initial, when present, shifts all integrals."""
        return self._cumulative('cumulative_simpson',y,x,dx,initial,out)

    def fixed_quad(self, func, a, b, *, n=5, out=None):
        """Fixed Gauss-Legendre rule; func takes a scalar, no error estimate."""
        return self._raw.fixed_quad(func,a,b,order=n,out=out)

    def newton_cotes(self, rn, *, equal=False, out=None):
        """Return weights/error_coeff for an integer order or relative node vector.

        Native endpoints are zero and order. equal=True requests the native
        equal-spacing rule even for unequal interior positions.
        """
        if np.ndim(rn) == 0:
            if isinstance(rn,(bool,np.bool_)):
                raise TypeError('rule order must be an integer, not bool')
            order = operator.index(rn)
            if order < 0:
                raise ValueError('rule order must be nonnegative')
            return self._raw.newton_cotes_order(m=order+1,out=out)
        return self._raw.newton_cotes_nodes(rn,equal=int(equal) if isinstance(equal,(bool,np.bool_)) else equal,out=out)

    _weights = {None:0, 'cos':1, 'sin':2, 'alg':3, 'alg-loga':4,
                'alg-logb':5, 'alg-log':6, 'cauchy':7}

    def quad(self, func, a, b, *, epsabs=1.49e-8, epsrel=1.49e-8, limit=50,
             points=None, weight=None, wvar=None, limlst=50, maxp1=50, out=None):
        """Native QUADPACK estimate/error/evaluation count, with optional weights.

        Algebraic weights use wvar=(alpha,beta); other weights use one scalar.
        points=None omits breakpoints; points=[] supplies an empty vector.
        """
        if weight not in self._weights:
            raise ValueError('unknown quadrature weight')
        mode=self._weights[weight]
        first=second=np.nan
        if wvar is not None:
            if mode in (3,4,5,6):
                parameters=np.asarray(wvar)
                if parameters.shape!=(2,):raise ValueError('algebraic wvar must have two entries')
                first,second=parameters
            else:first=wvar
        return self._adaptive.quad(func,a,b,() if points is None else points,
            epsabs=epsabs,epsrel=epsrel,limit=limit,has_points=int(points is not None),
            weight=mode,wvar=first,wvar2=second,limlst=limlst,maxp1=maxp1,out=out)

    def quad_vec(self, func, a, b, *, n_components, epsabs=1.e-200, epsrel=1.e-8,
                 limit=10000, points=None, norm='2', out=None):
        """Native componentwise adaptive integration; func(x) returns n_components values.

        The native implementation integrates components separately, rather than
        sharing SciPy's adaptive vector-evaluation strategy.
        """
        if norm not in ('2','max'):raise ValueError('norm must be 2 or max')
        return self._adaptive.quad_vec(func,a,b,() if points is None else points,
            epsabs=epsabs,epsrel=epsrel,limit=limit,has_points=int(points is not None),
            norm=0 if norm=='2' else 1,m=n_components,out=out)
