# SPDX-License-Identifier: MIT
"""Python conventions above generated native quadrature transport."""
import operator
import numpy as np
from ._runtime import ArrayResult
from .ode import ODESolvers
from .bvp import BVPSolvers


class Integration:
    """Sampled/adaptive integration, sphere rules and real/complex ODE solvers.

    Quadrature methods return ArrayResult with native integer status codes.
    ODE methods return owned results or copied legacy arrays as documented.
    Sample axes and broadcasting are not implemented by this initial facade.
    """
    def __init__(self, raw, adaptive=None, multidimensional=None, nested=None, ode=None, complex_ode=None,
                 bvp=None, complex_bvp=None):
        self._raw = raw
        self._adaptive = adaptive
        self._multidimensional = multidimensional
        self._nested = nested
        self._ode = ODESolvers(ode,complex_ode) if ode is not None or complex_ode is not None else None
        self._bvp = BVPSolvers(bvp,complex_bvp) if bvp is not None or complex_bvp is not None else None

    def solve_bvp(self,*args,**kwargs):
        """Solve a native real/complex boundary-value problem; return an owned result."""
        return self._bvp.solve_bvp(*args,**kwargs)

    def solve_ivp(self, *args, **kwargs):
        """Solve a native real/complex initial-value problem; return an owned result."""
        return self._ode.solve_ivp(*args,**kwargs)

    def odeint(self, *args, **kwargs):
        """Native real odeint with Python argument order and copied outputs."""
        return self._ode.odeint(*args,**kwargs)

    def odeint_result(self, *args, **kwargs):
        """SciFort extension: return an owned native odeint result."""
        return self._ode.odeint_result(*args,**kwargs)

    @staticmethod
    def _bound(value):
        if callable(value):
            return value
        scalar = np.asarray(value)
        if scalar.ndim or scalar.dtype.kind not in 'biuf':
            raise TypeError('bound must be a real scalar or callable')
        constant = float(scalar)
        return lambda *coordinates: constant

    def dblquad(self, func, a, b, gfun, hfun, *, epsabs=1.49e-8,
                epsrel=1.49e-8, limit=50, out=None):
        """Integrate func(y,x); inner bounds accept constants or functions of x."""
        return self._nested.dblquad(func,a,b,self._bound(gfun),self._bound(hfun),
            epsabs=epsabs,epsrel=epsrel,limit=limit,out=out)

    def tplquad(self, func, a, b, gfun, hfun, qfun, rfun, *, epsabs=1.49e-8,
                epsrel=1.49e-8, limit=50, out=None):
        """Integrate func(z,y,x); z bounds take (x,y), y bounds take x."""
        return self._nested.tplquad(func,a,b,self._bound(gfun),self._bound(hfun),
            self._bound(qfun),self._bound(rfun),epsabs=epsabs,epsrel=epsrel,
            limit=limit,out=out)

    def nquad(self, func, ranges, *, epsabs=1.49e-8, epsrel=1.49e-8,
              limit=50, out=None):
        """Integrate func(*coordinates), innermost first.

        ranges is a sequence of bound pairs or callables. Each callable receives
        only the outer coordinates in innermost-to-outermost order, as in SciPy.
        Tolerances and limit are shared across levels. Per-axis opts and args
        are not exposed; closures may capture parameters.
        """
        if not callable(func):
            raise TypeError('func must be callable')
        ranges = tuple(ranges)
        def bounds(axis, point):
            selected = ranges[axis-1]
            return selected(*(float(x) for x in point[axis:])) if callable(selected) else selected
        def integrand(point):
            return func(*(float(x) for x in point))
        return self._nested.nquad(integrand,len(ranges),bounds,epsabs=epsabs,
            epsrel=epsrel,limit=limit,out=out)

    def lebedev_rule(self, order, *, out=None):
        """Return points (3,m), weights (m,) and n_used for a native sphere rule."""
        query = self._nested.lebedev_size(order)
        if query.status:
            return ArrayResult(query.status,dict(points=np.empty((3,0),order='F'),
                weights=np.empty(0),n_used=0))
        return self._nested.lebedev_rule(order,r=3,m=query.outputs['count'],out=out)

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

    def tanhsinh(self, func, a, b, *, maxlevel=10, minlevel=2, atol=0.,
                 rtol=np.finfo(np.float64).eps**.75, out=None):
        """Native double-exponential integration; error is a refinement estimate."""
        return self._multidimensional.tanhsinh(func,a,b,maxlevel=maxlevel,minlevel=minlevel,
                                             atol=atol,rtol=rtol,out=out)

    def qmc_quad(self, func, a, b, state, *, n_estimates=8, n_points=1024, out=None):
        """Native scrambled-Halton replicates, using an explicit SciFort RNG owner."""
        return self._multidimensional.qmc_quad(state=state,f=func,a=a,b=b,n_estimates=n_estimates,
                                              n_points=n_points,out=out)

    _cubature_rules={'gk21':0,'gk15':1,'gauss-kronrod':2,'genz-malik':3}

    @staticmethod
    def _cubature_points(a,points):
        bounds=np.asarray(a)
        if bounds.ndim!=1:raise ValueError('bounds must be one-dimensional')
        if points is None:return np.empty((bounds.size,0),order='F')
        data=np.asarray(points)
        if data.ndim!=2 or data.shape[1]!=bounds.size:
            raise ValueError('points must have shape (point_count, coordinate_count)')
        return data.T

    def cubature(self, func, a, b, *, points=None, rule='gk21', rtol=1e-8,
                 atol=0., max_subdivisions=10000, out=None):
        """Native scalar cubature; Python avoidance points are rows of coordinates."""
        if rule not in self._cubature_rules:raise ValueError('unknown cubature rule')
        return self._multidimensional.cubature(func,a,b,self._cubature_points(a,points),
            has_points=int(points is not None),rule=self._cubature_rules[rule],rtol=rtol,
            atol=atol,max_subdivisions=max_subdivisions,out=out)

    def cubature_vec(self, func, a, b, *, n_components, points=None, rule='gk21',
                     rtol=1e-8, atol=0., max_subdivisions=10000, out=None):
        """Native shared-evaluation vector cubature; func(point) returns n_components values."""
        if rule not in self._cubature_rules:raise ValueError('unknown cubature rule')
        return self._multidimensional.cubature_vec(func,a,b,self._cubature_points(a,points),
            has_points=int(points is not None),rule=self._cubature_rules[rule],rtol=rtol,
            atol=atol,max_subdivisions=max_subdivisions,m=n_components,out=out)
