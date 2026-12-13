# SPDX-License-Identifier: MIT
"""Owned one-dimensional polynomial objects over generated native adapters."""
import numpy as np
from operator import index
from ._spatial_transforms import _real
from .interpolate import _checked, _capacity

POLYNOMIAL_GROUPS = ('interpolate_polynomial_ownership','interpolate_cubic',
                    'interpolate_cubic_scalar','interpolate_cubic_channels',
                    'interpolate_ppoly_real','interpolate_ppoly_complex',
                    'interpolate_bpoly_real','interpolate_bpoly_complex')


def _owner(groups,label):
    raw=groups['interpolate_polynomial_ownership']
    return _checked(getattr(raw,label+'_create')())['handle']


class _PolynomialOwner:
    def _adopt(self,groups,label,handle,shape):
        self._groups,self._label,self._handle,self._data_shape=groups,label,handle,tuple(shape)
        self._raw=groups['interpolate_'+label]
        return self

    @property
    def closed(self):return self._handle.closed

    @property
    def valid(self):
        return False if self.closed else bool(_checked(self._raw.valid(self._handle))['values'])

    def close(self):self._handle.close()

    def __enter__(self):
        if self.closed:raise ValueError('polynomial is closed')
        return self

    def __exit__(self,*args):self.close()

    def __copy__(self):raise TypeError('construct an independent polynomial explicitly')

    def __deepcopy__(self,memo):return self.__copy__()

    def __reduce_ex__(self,protocol):raise TypeError('native polynomial owners cannot be pickled')


class _PiecewisePolynomial(_PolynomialOwner):
    _family=''
    def __init__(self,groups,c,x,*,extrapolate=None,periodic=None):
        c=np.asarray(c)
        if c.ndim<2:raise ValueError('coefficients need degree and interval axes')
        shape=c.shape[2:]
        channels=int(np.prod(shape,dtype=object))
        if channels<1:raise ValueError('polynomial needs at least one channel')
        kind='complex' if np.iscomplexobj(c) else 'real'
        label=self._family+'_'+kind
        self._adopt(groups,label,_owner(groups,label),shape)
        try:
            cube=c.reshape(c.shape[:2]+(channels,),order='F')
            _checked(self._raw.from_channel(cube,_real(x,1),destination=self._handle,
                                           extrapolate=extrapolate,periodic=periodic))
        except BaseException:
            self.close()
            raise

    @property
    def x(self):
        with self._handle._lock:
            return _capacity(self._raw,'knots',self._handle)['values']

    @property
    def c(self):
        with self._handle._lock:
            values=_capacity(self._raw,'coefficients',self._handle)['values']
        return values.reshape(values.shape[:2]+self._data_shape,order='F')

    def __call__(self,t,nu=None,*,extrapolate=None):
        query=_real(t)
        values=_checked(self._raw.evaluate_array(self._handle,query.ravel(order='F'),nu=nu,
            extrapolate=extrapolate,n_values1=query.size,
            n_values2=int(np.prod(self._data_shape,dtype=object))))['values']
        return values.reshape(query.shape+self._data_shape,order='F')

    def _derived(self,method,nu):
        handle=_owner(self._groups,self._label)
        try:
            _checked(getattr(self._raw,method)(self._handle,nu=nu,destination=handle))
            return type(self).__new__(type(self))._adopt(
                self._groups,self._label,handle,self._data_shape)
        except BaseException:
            handle.close()
            raise

    def derivative(self,nu=None):return self._derived('derivative',nu)

    def antiderivative(self,nu=None):return self._derived('antiderivative',nu)

    def integrate(self,a,b,*,extrapolate=None):
        values=_checked(self._raw.integrate(self._handle,a,b,extrapolate=extrapolate,
            n_values1=int(np.prod(self._data_shape,dtype=object))))['values']
        return values.reshape(self._data_shape,order='F')

    def extend(self,c,x):
        c=np.asarray(c)
        if c.ndim<2 or c.shape[2:]!=self._data_shape:
            raise ValueError('extension channels must match the polynomial')
        cube=c.reshape(c.shape[:2]+(int(np.prod(self._data_shape,dtype=object)),),order='F')
        _checked(self._raw.extend_channels(self._handle,cube,_real(x,1)))

    def _convert(self,family,cls,*,extrapolate=None,periodic=None):
        label=family+'_'+self._label.rsplit('_',1)[1]
        handle=_owner(self._groups,label)
        try:
            raw=self._groups['interpolate_'+label]
            _checked(raw.from_other_basis(self._handle,destination=handle,
                                          extrapolate=extrapolate,periodic=periodic))
            return cls.__new__(cls)._adopt(self._groups,label,handle,self._data_shape)
        except BaseException:
            handle.close()
            raise


class PPoly(_PiecewisePolynomial):
    """Power coefficients ordered from highest degree to constant term."""
    _family='ppoly'

    def to_bernstein(self,**options):return self._convert('bpoly',BPoly,**options)

    def _roots(self,method,*,channel=0,root_solver=None,**options):
        if self._label!='ppoly_real':raise TypeError('native root solving requires real coefficients')
        if isinstance(channel,(bool,np.bool_)) or not isinstance(channel,(int,np.integer)):
            raise TypeError('channel must be an integer')
        channels=int(np.prod(self._data_shape,dtype=object))
        if not 0<=channel<channels:raise ValueError('channel outside polynomial data range')
        with self._handle._lock:
            if root_solver is not None:
                # The native solver's accumulation buffer has this capacity.
                # Call once: a snapshot callback may close the original owner.
                coefficients = self.c
                capacity = coefficients.shape[1]*(coefficients.shape[0]+4)+2
                raw = self._groups['interpolate_piecewise_callbacks']
                name = method.replace('_native', '_with_solver')
                outputs = _checked(getattr(raw,name)(
                    self._handle, root_solver=root_solver, channel=int(channel)+1,
                    n_values1=capacity, **options))
                return outputs['values'][:int(outputs['used_values1'])].copy()
            return _capacity(self._raw,method,self._handle,channel=int(channel)+1,**options)['values']

    def roots(self,*,channel=0,discontinuity=None,extrapolate=None,root_solver=None):
        return self._roots('roots_native',channel=channel,discontinuity=discontinuity,
                           extrapolate=extrapolate,root_solver=root_solver)

    def solve(self,y=None,*,channel=0,discontinuity=None,extrapolate=None,root_solver=None):
        return self._roots('solve_native',channel=channel,y=y,discontinuity=discontinuity,
                           extrapolate=extrapolate,root_solver=root_solver)


class BPoly(_PiecewisePolynomial):
    """Bernstein coefficients ordered by increasing basis index."""
    _family='bpoly'

    def to_power(self,**options):return self._convert('ppoly',PPoly,**options)


class CubicInterpolator(_PolynomialOwner):
    """Real native cubic fit; derivatives/antiderivatives return owned PPoly values."""
    def __init__(self,groups,fit_kind,x,y,**options):
        x=_real(x,1);y=_real(y)
        if y.ndim<1 or y.shape[0]!=len(x):raise ValueError('one observation row per knot is required')
        shape=y.shape[1:]
        channels=int(np.prod(shape,dtype=object))
        if channels<1:raise ValueError('fit needs at least one channel')
        if fit_kind!='spline' and shape:
            raise ValueError('native PCHIP, Akima and Hermite constructors require vector data')
        label='cubic_channels' if shape else 'cubic_scalar'
        self._adopt(groups,label,_owner(groups,label),shape)
        self._x=np.array(x,copy=True)
        try:
            if fit_kind=='spline':
                name='spline_channels' if shape else 'spline_scalar'
                for key in ('left_values','right_values'):
                    if options.get(key) is not None:options[key]=_real(options[key]).ravel(order='F')
                data=y.reshape((len(x),channels),order='F') if shape else y
            else:name,data=fit_kind,y
            _checked(getattr(groups['interpolate_cubic'],name)(x,data,destination=self._handle,**options))
        except BaseException:
            self.close()
            raise

    @property
    def x(self):
        if self.closed:raise ValueError('polynomial is closed')
        return self._x.copy()

    @property
    def c(self):
        values=_capacity(self._raw,'coefficients',self._handle)['values'][::-1]
        return values.reshape(values.shape[:2]+self._data_shape,order='F')

    def __call__(self,z,nu=0,*,extrapolate=None):
        if isinstance(nu,(bool,np.bool_)):raise TypeError('derivative order must be an integer')
        nu=index(nu)
        z=_real(z);method='evaluate_array' if nu==0 else 'derivative_array'
        options=dict(extrapolate=extrapolate)
        if nu!=0:options['order']=nu
        if self._data_shape:
            options.update(n_values1=z.size,n_values2=int(np.prod(self._data_shape,dtype=object)))
        values=_checked(getattr(self._raw,method)(self._handle,z.ravel(order='F'),**options))['values']
        return values.reshape(z.shape+self._data_shape,order='F')

    def integrate(self,a,b,*,extrapolate=None):
        options=dict(extrapolate=extrapolate)
        if self._data_shape:options['n_values1']=int(np.prod(self._data_shape,dtype=object))
        values=_checked(self._raw.integrate(self._handle,a,b,**options))['values']
        return np.asarray(values).reshape(self._data_shape,order='F')

    def to_ppoly(self):
        handle=_owner(self._groups,'ppoly_real')
        method='ppoly_from_'+self._label
        try:
            _checked(getattr(self._groups['interpolate_cubic'],method)(self._handle,destination=handle))
            return PPoly.__new__(PPoly)._adopt(self._groups,'ppoly_real',handle,self._data_shape)
        except BaseException:
            handle.close()
            raise

    def derivative(self,nu=None):
        with self.to_ppoly() as polynomial:return polynomial.derivative(nu)

    def antiderivative(self,nu=None):
        with self.to_ppoly() as polynomial:return polynomial.antiderivative(nu)


def from_derivatives(groups,x,derivatives,*,orders=None,order=None,extrapolate=None):
    x=_real(x,1);rows=[_real(row) for row in derivatives]
    if len(rows)!=len(x) or not rows:raise ValueError('one derivative array per knot is required')
    if any(row.ndim<1 or len(row)<1 for row in rows):raise ValueError('every knot needs a value')
    shape=rows[0].shape[1:]
    if any(row.shape[1:]!=shape for row in rows):raise ValueError('derivative channel shapes must agree')
    channels=int(np.prod(shape,dtype=object))
    counts=np.array([len(row) for row in rows],dtype=np.intc)
    table=np.zeros((len(x),int(counts.max()),channels),order='F')
    for i,row in enumerate(rows):table[i,:len(row),:]=row.reshape((len(row),channels),order='F')
    handle=_owner(groups,'bpoly_real')
    try:
        _checked(groups['interpolate_bpoly_real'].from_derivatives_channels(
            x,table,counts,orders=orders,order=order,extrapolate=extrapolate,destination=handle))
        return BPoly.__new__(BPoly)._adopt(groups,'bpoly_real',handle,shape)
    except BaseException:
        handle.close()
        raise
