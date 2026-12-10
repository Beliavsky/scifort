# SPDX-License-Identifier: MIT
"""Python conventions above generated native quadrature transport."""
import operator
import numpy as np


class Integration:
    """One-dimensional sampled integration and fixed scalar-callback quadrature.

    Methods return ArrayResult, preserving native integer status codes. Sample
    axes and broadcasting are not implemented by this initial facade.
    """
    def __init__(self, raw):
        self._raw = raw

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
