# SPDX-License-Identifier: MIT
"""NumPy argument conventions for generated native image-filter interfaces."""
import numpy as np
from ._filter_design import _count, _flag
from ._signal_arrays import numeric, axis as resolve_axis
from ._ndimage_regions import _ints, _int, _mask, _axes, _origin, _array, _out, _flat

FILTER_GROUPS=('ndimage_filters','ndimage_fourier','ndimage_gaussian','ndimage_generic',
               'ndimage_grey','ndimage_order','ndimage_vectorized')
_MODES=('reflect','grid-mirror','mirror','nearest','wrap','grid-wrap','constant','grid-constant','valid')


def _tag(x):return 'complex' if np.iscomplexobj(x) else 'real'


def _real(x,name='x'):
    x=numeric(x,name)
    if np.iscomplexobj(x):raise TypeError(name+' must be real for this native method')
    return x


def _vector(value,n,name,integer=False):
    a=_ints(value,name) if integer else np.asarray(value)
    if not integer and a.dtype.kind not in 'biuf':raise TypeError(name+' must be real')
    if a.ndim==0:return np.full(n,a.item(),np.intc if integer else np.float64)
    if a.shape!=(n,):raise ValueError(name+' needs one entry per selected axis')
    return np.array(a,dtype=np.intc if integer else np.float64,copy=True)


def _mode_code(mode,valid=False):
    if not isinstance(mode,str) or mode not in _MODES or mode=='valid' and not valid:
        raise ValueError('unsupported boundary mode')
    return _MODES.index(mode)


def _boundaries(mode,d,selected,valid=False):
    if mode is None:return dict(mode=None,modes=None)
    if isinstance(mode,str):
        _mode_code(mode,valid)
        return dict(mode=mode,modes=None)
    modes=list(mode)
    if len(modes)!=len(selected):raise ValueError('mode needs one entry per selected axis')
    return dict(mode=None,modes=np.array([_mode_code(value) for value in modes],np.intc))


def _selected(x,axes):
    values=_axes(axes,x.ndim)
    selected=np.arange(1,x.ndim+1,dtype=np.intc) if values is None else values
    return values,selected


def _single_mode(mode):
    if mode is not None:_mode_code(mode)
    return mode


class FilterOperations:
    """Native binary64 filtering with NumPy shapes and zero-based axes."""

    def _filtered(self,group,name,x,shape=None,**options):
        shape=x.shape if shape is None else tuple(shape)
        _array(options,'x',x);_out(options,'y',shape)
        return self._call(group,name,**options)['y'].reshape(shape,order='F').copy()

    def gaussian_filter(self,x,sigma,order=0,mode='reflect',cval=0.,truncate=4.,*,radius=None,axes=None):
        x=numeric(x,'x');axes,selected=_selected(x,axes);q=len(selected)
        options=dict(sigma=_vector(sigma,q,'sigma'),order=_vector(order,q,'order',True),
            radius=None if radius is None else _vector(radius,q,'radius',True),axes=axes,cval=cval,truncate=truncate)
        options.update(_boundaries(mode,x.ndim,selected))
        return self._filtered('ndimage_gaussian','gaussian_'+_tag(x)+'_vector',x,**options)

    def gaussian_filter1d(self,x,sigma,axis=-1,order=0,mode='reflect',cval=0.,truncate=4.,*,radius=None):
        x=numeric(x,'x')
        return self._filtered('ndimage_gaussian','gaussian1d_'+_tag(x),x,sigma=sigma,
            axis=resolve_axis(axis,x.ndim)+1,order=order,mode=_single_mode(mode),cval=cval,truncate=truncate,radius=radius)

    def _gaussian_summary(self,name,x,sigma,mode,cval,truncate):
        x=_real(x)
        return self._filtered('ndimage_gaussian',name+'_vector',x,sigma=_vector(sigma,x.ndim,'sigma'),
            mode=_single_mode(mode),cval=cval,truncate=truncate)

    def gaussian_gradient_magnitude(self,x,sigma,mode='reflect',cval=0.,truncate=4.):
        return self._gaussian_summary('gradient_magnitude',x,sigma,mode,cval,truncate)

    def gaussian_laplace(self,x,sigma,mode='reflect',cval=0.,truncate=4.):
        return self._gaussian_summary('gaussian_laplace',x,sigma,mode,cval,truncate)

    def uniform_filter(self,x,size=3,mode='reflect',cval=0.,*,axes=None):
        x=numeric(x,'x');axes,selected=_selected(x,axes)
        options=dict(sizes=_vector(size,len(selected),'size',True),axes=axes,cval=cval)
        options.update(_boundaries(mode,x.ndim,selected))
        return self._filtered('ndimage_filters','uniform_'+_tag(x)+'_vector',x,**options)

    def _filter1d(self,name,x,size,axis,mode,cval,origin):
        x=numeric(x,'x') if name=='uniform' else _real(x)
        method='uniform1d_'+_tag(x) if name=='uniform' else name+'_filter1d'
        return self._filtered('ndimage_filters',method,x,filter_size=_count(size,'size',minimum=1),
            axis=resolve_axis(axis,x.ndim)+1,mode=_single_mode(mode),cval=cval,origin=origin)

    def uniform_filter1d(self,x,size,axis=-1,mode='reflect',cval=0.,origin=0):
        return self._filter1d('uniform',x,size,axis,mode,cval,origin)

    def minimum_filter1d(self,x,size,axis=-1,mode='reflect',cval=0.,origin=0):
        return self._filter1d('minimum',x,size,axis,mode,cval,origin)

    def maximum_filter1d(self,x,size,axis=-1,mode='reflect',cval=0.,origin=0):
        return self._filter1d('maximum',x,size,axis,mode,cval,origin)

    def _kernel_filter(self,name,x,weights,mode,cval,axis=None,origin=None):
        x=numeric(x,'x');weights=numeric(weights,'weights')
        complex_values=np.iscomplexobj(x) or np.iscomplexobj(weights)
        if complex_values:x=x.astype(np.complex128,copy=False);weights=weights.astype(np.complex128,copy=False)
        options=dict(cval=cval)
        if axis is None:
            if weights.ndim!=x.ndim:raise ValueError('kernel rank must match the image rank')
            _array(options,'weights',weights)
            options.update(_boundaries(mode,x.ndim,np.arange(1,x.ndim+1)))
        else:
            if weights.ndim!=1:raise ValueError('weights must be a vector')
            options.update(weights=weights,axis=resolve_axis(axis,x.ndim)+1,origin=origin,mode=_single_mode(mode))
        return self._filtered('ndimage_filters',name+'_'+_tag(x),x,**options)

    def correlate(self,x,weights,mode='reflect',cval=0.):
        return self._kernel_filter('correlate',x,weights,mode,cval)

    def convolve(self,x,weights,mode='reflect',cval=0.):
        return self._kernel_filter('convolve',x,weights,mode,cval)

    def correlate1d(self,x,weights,axis=-1,mode='reflect',cval=0.,origin=0):
        return self._kernel_filter('correlate1d',x,weights,mode,cval,axis,origin)

    def convolve1d(self,x,weights,axis=-1,mode='reflect',cval=0.,origin=0):
        return self._kernel_filter('convolve1d',x,weights,mode,cval,axis,origin)

    def sobel(self,x,axis=-1,mode='reflect',cval=0.):
        x=_real(x)
        return self._filtered('ndimage_filters','sobel',x,axis=resolve_axis(axis,x.ndim)+1,mode=_single_mode(mode),cval=cval)

    def prewitt(self,x,axis=-1,mode='reflect',cval=0.):
        x=_real(x)
        return self._filtered('ndimage_filters','prewitt',x,axis=resolve_axis(axis,x.ndim)+1,mode=_single_mode(mode),cval=cval)

    def laplace(self,x,mode='reflect',cval=0.):
        return self._filtered('ndimage_filters','laplace',_real(x),mode=_single_mode(mode),cval=cval)

    def _window(self,x,size,footprint,mode,cval,origin,axes,*,structure=None,valid=False):
        axes,selected=_selected(x,axes);q=len(selected)
        foot=None if footprint is None else _mask(footprint,'footprint')
        element=None if structure is None else _real(structure,'structure')
        if foot is not None and foot.ndim!=q or element is not None and element.ndim!=q:
            raise ValueError('stencil rank must equal the selected-axis count')
        if size is None and foot is None and element is None:raise ValueError('size, footprint or structure is required')
        # Python follows SciPy's precedence: explicit stencils override size.
        widths=None if foot is not None or element is not None else _vector(size,q,'size',True)
        origins=_origin(origin,q)
        options=dict(sizes=widths,origin=None if origins is None or not np.any(origins) else origins,axes=axes,cval=cval)
        options.update(_boundaries(mode,x.ndim,selected,valid))
        _array(options,'footprint',foot,boolean=True)
        return options,element,selected,foot

    def _order_filter(self,name,x,size,footprint,mode,cval,origin,axes,**parameters):
        x=_real(x);options,_,_,_=self._window(x,size,footprint,mode,cval,origin,axes)
        if name in ('minimum','maximum') and axes is not None and (footprint is not None or options['origin'] is not None):
            parameters['rank_value']=0 if name=='minimum' else -1
            name='rank_filter'
        options.update(parameters)
        return self._filtered('ndimage_order',name+'_vector',x,**options)

    def minimum_filter(self,x,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._order_filter('minimum',x,size,footprint,mode,cval,origin,axes)

    def maximum_filter(self,x,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._order_filter('maximum',x,size,footprint,mode,cval,origin,axes)

    def median_filter(self,x,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._order_filter('median_filter',x,size,footprint,mode,cval,origin,axes)

    def rank_filter(self,x,rank,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._order_filter('rank_filter',x,size,footprint,mode,cval,origin,axes,rank_value=_int(rank,'rank'))

    def percentile_filter(self,x,percentile,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._order_filter('percentile_filter',x,size,footprint,mode,cval,origin,axes,percentile=percentile)

    def _grey(self,name,x,size,footprint,structure,mode,cval,origin,axes):
        x=_real(x);options,element,_,_=self._window(x,size,footprint,mode,cval,origin,axes,structure=structure)
        _array(options,'structure',element)
        return self._filtered('ndimage_grey',name,x,**options)

    def grey_dilation(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('grey_dilation',x,size,footprint,structure,mode,cval,origin,axes)

    def grey_erosion(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('grey_erosion',x,size,footprint,structure,mode,cval,origin,axes)

    def grey_opening(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('grey_opening',x,size,footprint,structure,mode,cval,origin,axes)

    def grey_closing(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('grey_closing',x,size,footprint,structure,mode,cval,origin,axes)

    def morphological_gradient(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('morphological_gradient',x,size,footprint,structure,mode,cval,origin,axes)

    def morphological_laplace(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('morphological_laplace',x,size,footprint,structure,mode,cval,origin,axes)

    def white_tophat(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('white_tophat',x,size,footprint,structure,mode,cval,origin,axes)

    def black_tophat(self,x,size=None,footprint=None,structure=None,mode='reflect',cval=0.,origin=0,*,axes=None):
        return self._grey('black_tophat',x,size,footprint,structure,mode,cval,origin,axes)

    def _fourier(self,name,x,value,n,axis):
        x=numeric(x,'x').astype(np.complex128,copy=False)
        key='sigma' if name=='gaussian' else 'shift' if name=='shift' else 'sizes'
        options={key:_vector(value,x.ndim,key),'n':n,'axis':resolve_axis(axis,x.ndim)+1}
        return self._filtered('ndimage_fourier','fourier_'+name+'_vector',x,**options)

    def fourier_gaussian(self,x,sigma,n=-1,axis=-1):return self._fourier('gaussian',x,sigma,n,axis)
    def fourier_uniform(self,x,size,n=-1,axis=-1):return self._fourier('uniform',x,size,n,axis)
    def fourier_shift(self,x,shift,n=-1,axis=-1):return self._fourier('shift',x,shift,n,axis)
    def fourier_ellipsoid(self,x,size,n=-1,axis=-1):return self._fourier('ellipsoid',x,size,n,axis)

    def generic_filter(self,x,function,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None,
                       extra_arguments=(),extra_keywords=None):
        x=numeric(x,'x');options,_,_,_=self._window(x,size,footprint,mode,cval,origin,axes)
        if not callable(function):raise TypeError('function must be callable')
        keywords={} if extra_keywords is None else dict(extra_keywords)
        options['func']=lambda values:np.asarray([function(values,*extra_arguments,**keywords)])
        return self._filtered('ndimage_generic','generic_filter_'+_tag(x),x,**options)

    def generic_filter1d(self,x,function,filter_size,axis=-1,mode='reflect',cval=0.,origin=0,*,
                         extra_arguments=(),extra_keywords=None):
        x=numeric(x,'x');axis=resolve_axis(axis,x.ndim)
        if not callable(function):raise TypeError('function must be callable')
        keywords={} if extra_keywords is None else dict(extra_keywords)
        def invoke(values):
            result=np.full(x.shape[axis],np.nan,dtype=x.dtype)
            returned=function(values,result,*extra_arguments,**keywords)
            return result if returned is None else returned
        return self._filtered('ndimage_generic','generic_filter1d_'+_tag(x),x,func=invoke,
            filter_size=_count(filter_size,'filter_size',minimum=1),axis=axis+1,
            mode=_single_mode(mode),cval=cval,origin=origin)

    def _generic_derivative(self,name,x,function,mode,cval,axes,extra_arguments,extra_keywords):
        x=numeric(x,'x');axes,selected=_selected(x,axes)
        if not callable(function):raise TypeError('derivative must be callable')
        keywords={} if extra_keywords is None else dict(extra_keywords)
        def invoke(xs,values,axis,ys,boundary,fill):
            source=values.reshape(tuple(xs),order='F');shape=tuple(ys)
            result=np.full(shape,np.nan,dtype=x.dtype)
            returned=function(source,int(axis[0])-1,result,_MODES[int(boundary[0])],fill[0].item(),
                *extra_arguments,**keywords)
            result=np.asarray(result if returned is None else returned)
            if result.shape!=shape:raise ValueError('derivative returned the wrong array shape')
            return _flat(result)
        parameter='derivative2' if name=='generic_laplace' else 'derivative'
        options={parameter:invoke,'axes':axes,'cval':cval}
        options.update(_boundaries(mode,x.ndim,selected))
        if options['modes'] is not None and len(selected)==x.ndim:
            full=np.zeros(x.ndim,np.intc)
            for axis,code in zip(selected,options['modes']):full[int(axis)-1]=code
            options['modes']=full
        return self._filtered('ndimage_generic',name+'_'+_tag(x),x,**options)

    def generic_gradient_magnitude(self,x,derivative,mode='reflect',cval=0.,*,axes=None,
                                   extra_arguments=(),extra_keywords=None):
        return self._generic_derivative('generic_gradient_magnitude',x,derivative,mode,cval,axes,extra_arguments,extra_keywords)

    def generic_laplace(self,x,derivative2,mode='reflect',cval=0.,*,axes=None,
                        extra_arguments=(),extra_keywords=None):
        return self._generic_derivative('generic_laplace',x,derivative2,mode,cval,axes,extra_arguments,extra_keywords)

    def _vectorized(self,x,function,size,footprint,mode,cval,origin,axes,batch_size,channels,flat_output,complex_output):
        x=numeric(x,'x');options,_,selected,foot=self._window(x,size,footprint,mode,cval,origin,axes,valid=True)
        if not callable(function):raise TypeError('function must be callable')
        shape=list(x.shape)
        if isinstance(mode,str) and mode=='valid':
            widths=foot.shape if foot is not None else options['sizes']
            for axis,width in zip(selected,widths):shape[int(axis)-1]-=int(width)-1
            if any(n<1 for n in shape):raise ValueError('valid window does not fit the image')
        flat_output=_flag(flat_output,'flat_output')
        xc=np.iscomplexobj(x);yc=xc if complex_output is None else _flag(complex_output,'complex_output')
        tag=('complex' if xc else 'real') if xc==yc else 'c2r' if xc else 'r2c'
        multi=channels is not None
        if multi:
            channels=_count(channels,'channels',minimum=1)
            flattened=flat_output or x.ndim==15
            native_shape=(int(np.prod(shape,dtype=object)),channels) if flattened else (*shape,channels)
            method='vectorized_filter_multi_'+tag+('_flat' if flattened else '_grid')
        else:native_shape=shape;method='vectorized_filter_'+tag
        options.update(func=lambda windows:function(windows,axis=0),batch_size=batch_size)
        value=self._filtered('ndimage_vectorized',method,x,shape=native_shape,**options)
        if multi and not flat_output:value=value.reshape((*shape,channels),order='F').copy()
        return value

    def vectorized_filter(self,x,function,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,axes=None,
                          batch_size=None,complex_output=None):
        return self._vectorized(x,function,size,footprint,mode,cval,origin,axes,batch_size,None,False,complex_output)

    def vectorized_filter_multi(self,x,function,channels,size=None,footprint=None,mode='reflect',cval=0.,origin=0,*,
                                axes=None,batch_size=None,flat_output=False,complex_output=None):
        return self._vectorized(x,function,size,footprint,mode,cval,origin,axes,batch_size,channels,flat_output,complex_output)
