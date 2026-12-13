# SPDX-License-Identifier: MIT
"""NumPy conventions for generated cardinal-spline filtering and transforms."""
from typing import NamedTuple
import numpy as np
from ._filter_design import _count, _flag
from ._signal_arrays import numeric, axis as resolve_axis
from ._ndimage_regions import REGION_GROUPS, RegionOperations
from ._ndimage_filters import FILTER_GROUPS, FilterOperations

NDIMAGE_GROUPS=('spline_nd_ownership','spline_nd','spline_nd_plan','spline_nd_tensor')+REGION_GROUPS+FILTER_GROUPS


class SplineGradientResult(NamedTuple):
    values: object
    gradient: np.ndarray


class SplineHessianResult(NamedTuple):
    values: object
    gradient: np.ndarray
    hessian: np.ndarray


class SplineAffineGradientResult(NamedTuple):
    values: np.ndarray
    dmatrix: np.ndarray
    doffset: np.ndarray


class SplineAffineHessianResult(NamedTuple):
    values: np.ndarray
    dmatrix: np.ndarray
    doffset: np.ndarray
    hmatrix: np.ndarray
    hcross: np.ndarray
    hoffset: np.ndarray


def _flat(value):return np.array(value.ravel(order='F'),copy=True)
def _extents(shape):return np.array(shape,dtype=np.intc)
def _tag(value):return 'complex' if np.iscomplexobj(value) else 'real'
def _product(shape):return int(np.prod(shape,dtype=object))


def _shape(value,rank=None):
    shape=tuple(_count(n,'output extent',minimum=1) for n in value)
    if not 1<=len(shape)<=15 or rank is not None and len(shape)!=rank:
        raise ValueError('output_shape has an invalid rank')
    return shape


def _real(value,name):
    value=np.asarray(value)
    if value.dtype.kind not in 'biuf':raise TypeError(name+' must be real numeric data')
    return np.array(value,dtype=np.float64,order='F',copy=True)


def _vector(value,n,name):
    value=_real(value,name)
    if value.ndim==0:return np.full(n,float(value))
    if value.shape!=(n,):raise ValueError(name+' has the wrong length')
    return value


def _queries(coords,d):
    coords=_real(coords,'coordinates')
    if not 1<=coords.ndim<=16 or coords.shape[0]!=d:
        raise ValueError('coordinates need a leading source-dimension axis')
    return coords,coords.shape[1:]


def _rank_array(options,name,value):
    options[name]=_flat(value);options[name+'_shape']=_extents(value.shape)


def _destination(options,name,shape):
    options[name+'_shape']=_extents(shape);options['n_'+name]=_product(shape)


def _reshape(values,shape):
    return values.reshape(shape,order='F').copy() if shape else values[0].item()


def _mapping(function,d,batch=False):
    if not callable(function):raise TypeError('mapping must be callable')
    def invoke(indices):
        argument=indices-1 if batch else tuple(int(i)-1 for i in indices)
        result=_real(function(argument),'mapping result')
        expected=(d,indices.shape[1]) if batch else (d,)
        if result.shape!=expected:raise ValueError('mapping returned the wrong coordinate shape')
        return result+1.0
    return invoke


class NDImage(RegionOperations,FilterOperations):
    """Spline operations with zero-based coordinates/axes and NumPy array shapes."""
    def __init__(self,groups):self._groups=groups

    def _call(self,group,name,**options):
        result=getattr(self._groups[group],name)(**options)
        if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
        return result.outputs

    def spline_filter(self,x,order=3,mode='mirror'):
        x=numeric(x,'x');options=dict(order=order,mode=mode)
        _rank_array(options,'x',x);_destination(options,'y',x.shape)
        value=self._call('spline_nd','filter_all_'+_tag(x),**options)['y']
        return _reshape(value,x.shape)

    def spline_filter1d(self,x,order=3,axis=-1,mode='mirror'):
        x=numeric(x,'x');options=dict(order=order,mode=mode,axis=resolve_axis(axis,x.ndim)+1)
        _rank_array(options,'x',x);_destination(options,'y',x.shape)
        return _reshape(self._call('spline_nd','filter_axis_'+_tag(x),**options)['y'],x.shape)

    def cubic_coefficients(self,x):return self._coefficients(x,'cubic')
    def quadratic_coefficients(self,x):return self._coefficients(x,'quadratic')

    def _coefficients(self,x,name):
        x=numeric(x,'x');options={};_rank_array(options,'x',x);_destination(options,'y',x.shape)
        return _reshape(self._call('spline_nd',name+'_'+_tag(x),**options)['y'],x.shape)

    def map_coordinates(self,x,coordinates,order=3,mode='constant',cval=0,prefilter=True):
        x=numeric(x,'x');coords,shape=_queries(coordinates,x.ndim)
        options=dict(coords=(coords+1.).reshape(x.ndim,-1,order='F').copy(order='F'),
                     n_values1=_product(shape),order=order,mode=mode,cval=cval,prefilter=prefilter)
        _rank_array(options,'coeff',x)
        return _reshape(self._call('spline_nd','coordinates_'+_tag(x),**options)['values'],shape)

    def map_coordinates_grid(self,x,coordinates,order=None,mode=None,cval=None,prefilter=None):
        x=numeric(x,'x');coords,shape=_queries(coordinates,x.ndim);shape=_shape(shape)
        options=dict(order=order,mode=mode,cval=cval,prefilter=prefilter)
        _rank_array(options,'x',x);_rank_array(options,'coords',coords+1.);_destination(options,'y',shape)
        return _reshape(self._call('spline_nd','coordinate_grid_'+_tag(x),**options)['y'],shape)

    def _transform(self,name,x,shape,**options):
        _rank_array(options,'x',x);_destination(options,'y',shape)
        return _reshape(self._call('spline_nd',name+'_'+_tag(x),**options)['y'],shape)

    def affine_transform(self,x,matrix,offset=0,output_shape=None,order=3,mode='constant',cval=0,prefilter=True):
        x=numeric(x,'x');shape=x.shape if output_shape is None else _shape(output_shape,x.ndim)
        return self._transform('affine',x,shape,matrix=_real(matrix,'matrix'),offset=_vector(offset,x.ndim,'offset'),
            order=order,mode=mode,cval=cval,prefilter=prefilter)

    def shift(self,x,shift,order=3,mode='constant',cval=0,prefilter=True,output_shape=None):
        x=numeric(x,'x');shape=x.shape if output_shape is None else _shape(output_shape,x.ndim)
        return self._transform('shift',x,shape,displacement=_vector(shift,x.ndim,'shift'),
            order=order,mode=mode,cval=cval,prefilter=prefilter)

    def zoom(self,x,zoom,order=3,mode='constant',cval=0,prefilter=True,grid_mode=False):
        x=numeric(x,'x');factor=_real(zoom,'zoom');scalar=factor.ndim==0
        if not scalar and factor.shape!=(x.ndim,):raise ValueError('zoom needs one factor per axis')
        options=dict(factor=float(factor)) if scalar else dict(factors=factor)
        shape=self._call('spline_nd','zoom_shape_'+('scalar' if scalar else 'vector'),
            input_shape=_extents(x.shape),n_value1=x.ndim,**options)['value']
        name='zoom_'+_tag(x)+('_scalar' if scalar else '')
        _rank_array(options,'x',x);_destination(options,'y',tuple(shape))
        out=self._call('spline_nd',name,order=order,mode=mode,cval=cval,prefilter=prefilter,
                      grid_mode=_flag(grid_mode,'grid_mode'),**options)
        return _reshape(out['y'],tuple(shape))

    def rotate(self,x,angle,axes=(1,0),reshape=True,order=3,mode='constant',cval=0,prefilter=True):
        x=numeric(x,'x');axes=tuple(axes)
        if len(axes)!=2:raise ValueError('axes must contain two indices')
        ab=np.array([resolve_axis(a,x.ndim)+1 for a in axes],np.intc)
        shape=self._call('spline_nd','rotate_shape_nd',input_shape=_extents(x.shape),angle=angle,
            axes=ab,reshape=_flag(reshape,'reshape'),n_value1=x.ndim)['value']
        return self._transform('rotate',x,tuple(shape),angle=angle,axes=ab,reshape=reshape,
            order=order,mode=mode,cval=cval,prefilter=prefilter)

    def geometric_transform(self,x,mapping,output_shape=None,order=3,mode='constant',cval=0,prefilter=True):
        x=numeric(x,'x');shape=x.shape if output_shape is None else _shape(output_shape)
        return self._transform('geometric',x,shape,mapping=_mapping(mapping,x.ndim),
            order=order,mode=mode,cval=cval,prefilter=prefilter)

    def plan(self,x,order=3,mode='mirror',prefilter=True,cval=0):
        return SplinePlan(self,x,order=order,mode=mode,prefilter=prefilter,cval=cval)


class SplinePlan:
    """SciFort extension: owned spline coefficients reusable across coordinate queries."""
    def __init__(self,api,x,**options):
        self._api=api
        self._handle=api._call('spline_nd_ownership','plan_create')['handle']
        try:self.rebuild(x,**options)
        except BaseException:self._handle.close();raise

    def close(self):self._handle.close()
    def __enter__(self):return self
    def __exit__(self,*exc):self.close()

    def rebuild(self,x,order=3,mode='mirror',prefilter=True,cval=0):
        x=numeric(x,'x');options=dict(plan=self._handle,order=order,mode=mode,prefilter=prefilter,cval=cval)
        _rank_array(options,'x',x)
        self._api._call('spline_nd_plan','prepare_'+_tag(x),**options)
        self.shape=tuple(x.shape);self._category=_tag(x)
        return self

    def _call(self,name,**options):
        return self._api._call('spline_nd_plan',name+'_'+self._category,plan=self._handle,**options)

    def evaluate(self,coordinates,derivatives=0):
        derivative=_count(derivatives,'derivatives',maximum=2);d=len(self.shape)
        coords,shape=_queries(coordinates,d);m=_product(shape)
        options=dict(coords=(coords+1.).reshape(d,-1,order='F').copy(order='F'),n_values1=m)
        name=self._category if not derivative else ('gradient' if derivative==1 else 'hessian')+'_'+self._category
        if derivative==1:options.update(n_grad1=d,n_grad2=m)
        if derivative==2:options.update(n_gradient1=d,n_gradient2=m,n_hessian1=d,n_hessian2=d,n_hessian3=m)
        out=self._api._call('spline_nd_plan',name,plan=self._handle,**options)
        values=_reshape(out['values'],shape)
        if not derivative:return values
        gradient=out['grad' if derivative==1 else 'gradient'].reshape((d,*shape),order='F').copy()
        if derivative==1:return SplineGradientResult(values,gradient)
        return SplineHessianResult(values,gradient,out['hessian'].reshape((d,d,*shape),order='F').copy())

    def evaluate_grid(self,coordinates,derivatives=0):
        derivative=_count(derivatives,'derivatives',maximum=2);d=len(self.shape)
        coords,shape=_queries(coordinates,d);shape=_shape(shape)
        options={};_rank_array(options,'coords',coords+1.);_destination(options,'y',shape)
        if derivative:_destination(options,'gradient',(d,*shape))
        if derivative==2:_destination(options,'hessian',(d,d,*shape))
        name='grid'+('' if not derivative else '_gradient' if derivative==1 else '_hessian')
        out=self._call(name,**options);values=_reshape(out['y'],shape)
        if not derivative:return values
        gradient=_reshape(out['gradient'],(d,*shape))
        if derivative==1:return SplineGradientResult(values,gradient)
        return SplineHessianResult(values,gradient,_reshape(out['hessian'],(d,d,*shape)))

    def tensor_grid(self,axes):
        axes=[_real(a,'axis coordinates') for a in axes]
        if len(axes)!=len(self.shape) or any(a.ndim!=1 or not a.size for a in axes):
            raise ValueError('tensor_grid needs one nonempty vector per source axis')
        shape=tuple(a.size for a in axes);options=dict(plan=self._handle,lengths=_extents(shape),
            coordinates=np.concatenate([a+1. for a in axes]))
        _destination(options,'y',shape)
        out=self._api._call('spline_nd_tensor','tensor_'+self._category,**options)
        return _reshape(out['y'],shape)

    def affine(self,matrix,offset=0,output_shape=None,derivatives=0,batch_size=None):
        derivative=_count(derivatives,'derivatives',maximum=2);d=len(self.shape)
        shape=self.shape if output_shape is None else _shape(output_shape);q=len(shape);m=_product(shape)
        options=dict(matrix=_real(matrix,'matrix'),offset=_vector(offset,d,'offset'),batch_size=batch_size)
        _destination(options,'y',shape)
        if derivative:
            options.update(n_dmatrix1=d,n_dmatrix2=q,n_dmatrix3=m,n_doffset1=d,n_doffset2=m)
        if derivative==2:
            for name,dims in dict(hmatrix=(d,q,d,q,m),hcross=(d,q,d,m),hoffset=(d,d,m)).items():
                options.update({'n_'+name+str(i+1):n for i,n in enumerate(dims)})
        name='affine'+('' if not derivative else '_gradient' if derivative==1 else '_hessian')
        out=self._call(name,**options);values=_reshape(out['y'],shape)
        if not derivative:return values
        dm=_reshape(out['dmatrix'],(d,q,*shape));do=_reshape(out['doffset'],(d,*shape))
        if derivative==1:return SplineAffineGradientResult(values,dm,do)
        return SplineAffineHessianResult(values,dm,do,_reshape(out['hmatrix'],(d,q,d,q,*shape)),
            _reshape(out['hcross'],(d,q,d,*shape)),_reshape(out['hoffset'],(d,d,*shape)))

    def displacement(self,field,output_shape=None,matrix=None,offset=None,derivatives=0,batch_size=None):
        return self._displacement(field,output_shape,matrix,offset,derivatives,batch_size,False)

    def displacement_grid(self,field,matrix=None,offset=None,derivatives=0,batch_size=None):
        return self._displacement(field,None,matrix,offset,derivatives,batch_size,True)

    def _displacement(self,field,output_shape,matrix,offset,derivatives,batch_size,grid):
        derivative=_count(derivatives,'derivatives',maximum=2);d=len(self.shape)
        field=_real(field,'displacements')
        shape=_shape(field.shape[1:]) if grid else self.shape if output_shape is None else _shape(output_shape)
        if field.ndim<2 or field.shape[0]!=d:raise ValueError('field needs a leading source-dimension axis')
        if not grid and field.shape!=(d,_product(shape)):raise ValueError('flat field needs one column per output point')
        if (matrix is None)!=(offset is None):raise ValueError('matrix and offset must be supplied together')
        options=dict(matrix=None if matrix is None else _real(matrix,'matrix'),
            offset=None if offset is None else _vector(offset,d,'offset'),batch_size=batch_size)
        _destination(options,'y',shape)
        if grid:_rank_array(options,'field',field)
        else:options['displacements']=field
        if derivative:
            if grid:_destination(options,'gradient',(d,*shape))
            else:options.update(n_gradient1=d,n_gradient2=_product(shape))
        if derivative==2:
            if grid:_destination(options,'hessian',(d,d,*shape))
            else:options.update(n_hessian1=d,n_hessian2=d,n_hessian3=_product(shape))
        name='displacement'+('_grid' if grid else '')+('' if not derivative else '_gradient' if derivative==1 else '_hessian')
        out=self._call(name,**options);values=_reshape(out['y'],shape)
        if not derivative:return values
        gradient=_reshape(out['gradient'],(d,*shape))
        if derivative==1:return SplineGradientResult(values,gradient)
        return SplineHessianResult(values,gradient,_reshape(out['hessian'],(d,d,*shape)))

    def geometric(self,mapping,output_shape=None,batch=False,batch_size=None):
        shape=self.shape if output_shape is None else _shape(output_shape)
        batch=_flag(batch,'batch');options=dict(mapping=_mapping(mapping,len(self.shape),batch),batch_size=batch_size)
        _destination(options,'y',shape)
        return _reshape(self._call('geometric'+('_batch' if batch else ''),**options)['y'],shape)
