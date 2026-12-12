# SPDX-License-Identifier: MIT
"""Array layout and Python conventions for generated convolution interfaces."""
import numpy as np
from ._signal_arrays import numeric, axis as resolve_axis
from ._spectral import _integer

CONVOLUTION_GROUPS=('signal_convolution','signal_convolution2d',
                    'signal_fftconvolution','signal_convolution_nd')


def _checked(result):
    if result.status:
        raise ValueError('native convolution failed: status '+str(result.status))
    return result.outputs


def _pair(in1,in2,rank=None):
    a=numeric(in1,'in1').copy();b=numeric(in2,'in2').copy()
    if a.ndim!=b.ndim or rank is not None and a.ndim!=rank:
        raise ValueError('operands must have matching ranks'+(' of '+str(rank) if rank else ''))
    return a,b


def _axes(value,rank):
    if value is None:return None
    if isinstance(value,(int,np.integer)):value=(value,)
    try:result=[resolve_axis(a,rank,'axes') for a in value]
    except TypeError as error:raise TypeError('axes must be an integer or an iterable of integers') from error
    if not result or len(set(result))!=len(result):
        raise ValueError('axes must be nonempty and contain distinct indices')
    return np.asarray(result,dtype=np.int32)+1


def _suffix(a,b,packed=False):
    ca,cb=np.iscomplexobj(a),np.iscomplexobj(b)
    if packed:return ('c' if ca else 'r')+('c' if cb else 'r')
    if ca==cb:return 'complex' if ca else 'real'
    return 'complex_real' if ca else 'real_complex'


class Convolution:
    """Native convolution/correlation for matching operand ranks 1 through 15.

    Arrays use Python axes here; raw generated methods use one-based native axes.
    Shared input views are accepted and copied into disjoint native buffers.
    """
    def _configure_convolution(self,groups):self._convolution_groups=groups

    def _conv_call(self,group,procedure,**kwargs):
        return _checked(getattr(self._convolution_groups[group],procedure)(**kwargs))

    def _conv_shape(self,a,b,mode,axes=None):
        return self._conv_shape_extents(a.shape,b.shape,mode,axes)

    def _conv_shape_extents(self,n,m,mode,axes=None):
        result=self._conv_call('signal_convolution_nd','convolution_shape_nd',
            n=np.asarray(n,dtype=np.int32),m=np.asarray(m,dtype=np.int32),
            mode=mode,axes=axes,n_values1=len(n))
        return tuple(int(n) for n in result['values'])

    def _packed_convolution(self,group,target,a,b,shape,**options):
        method=target+'_'+_suffix(a,b,packed=True)
        out=self._conv_call(group,method,in1_shape=np.asarray(a.shape,dtype=np.int32),
            in2_shape=np.asarray(b.shape,dtype=np.int32),y_shape=np.asarray(shape,dtype=np.int32),
            in1=a.ravel(order='F'),in2=b.ravel(order='F'),n_y=int(np.prod(shape,dtype=object)),**options)
        return out['y'].reshape(shape,order='F')

    def _direct_convolution(self,target,in1,in2,mode,method):
        a,b=_pair(in1,in2);shape=self._conv_shape(a,b,mode)
        if a.ndim==1:
            return self._conv_call('signal_convolution',target+'_'+_suffix(a,b),
                in1=a,in2=b,mode=mode,method=method,n_values1=shape[0])['values']
        return self._packed_convolution('signal_convolution_nd',target+'_nd',a,b,shape,
                                        mode=mode,method=method)

    def convolve(self,in1,in2,mode=None,method=None):
        """Convolve using the native full/same/valid and auto/direct/fft choices."""
        return self._direct_convolution('convolve',in1,in2,mode,method)

    def correlate(self,in1,in2,mode=None,method=None):
        """Correlate, conjugating and reversing the second operand."""
        return self._direct_convolution('correlate',in1,in2,mode,method)

    def _fft_convolution(self,target,in1,in2,mode,axes):
        a,b=_pair(in1,in2);selected=_axes(axes,a.ndim)
        shape=self._conv_shape(a,b,mode,selected)
        if target=='fftconvolve' and a.ndim<=3 or target=='oaconvolve' and a.ndim==1:
            method=target+('_r'+str(a.ndim) if a.ndim>1 else '')+'_'+_suffix(a,b)
            kwargs=dict(zip(('a','b') if a.ndim>1 else ('in1','in2'),(a,b)))
            kwargs.update(mode=mode,**{'n_values'+str(i):n for i,n in enumerate(shape,1)})
            # The vector overlap-add function has no axis option; route explicit
            # selection through the native rank-independent entry point instead.
            if target=='fftconvolve':kwargs['axes']=selected
            elif selected is not None:
                return self._packed_convolution('signal_fftconvolution',target+'_nd',a,b,shape,
                                                mode=mode,axes=selected)
            return self._conv_call('signal_fftconvolution',method,**kwargs)['values']
        return self._packed_convolution('signal_fftconvolution',target+'_nd',a,b,shape,
                                        mode=mode,axes=selected)

    def fftconvolve(self,in1,in2,mode=None,axes=None):
        """FFT convolution, optionally along distinct zero-based Python axes."""
        return self._fft_convolution('fftconvolve',in1,in2,mode,axes)

    def oaconvolve(self,in1,in2,mode=None,axes=None):
        """Overlap-add convolution, optionally along selected Python axes."""
        return self._fft_convolution('oaconvolve',in1,in2,mode,axes)

    def _convolution2d(self,target,in1,in2,mode,boundary,fillvalue):
        a,b=_pair(in1,in2,2);shape=self._conv_shape(a,b,mode)
        return self._conv_call('signal_convolution2d',target+'_'+_suffix(a,b),
            in1=a,in2=b,mode=mode,boundary=boundary,fillvalue=fillvalue,
            n_values1=shape[0],n_values2=shape[1])['values']

    def convolve2d(self,in1,in2,mode=None,boundary=None,fillvalue=None):
        """Two-dimensional convolution with fill, wrap or symmetric boundaries."""
        return self._convolution2d('convolve2d',in1,in2,mode,boundary,fillvalue)

    def correlate2d(self,in1,in2,mode=None,boundary=None,fillvalue=None):
        """Two-dimensional correlation with native even-kernel centering."""
        return self._convolution2d('correlate2d',in1,in2,mode,boundary,fillvalue)

    def correlation_lags(self,in1_len,in2_len,mode=None):
        n=_integer(in1_len,'in1_len');m=_integer(in2_len,'in2_len')
        if not 1<=n<2**31 or not 1<=m<2**31:
            raise ValueError('signal lengths must be positive signed C-int values')
        shape=self._conv_shape_extents((n,),(m,),mode)
        return self._conv_call('signal_convolution','correlation_lags',in1_len=n,in2_len=m,
                              mode=mode,n_values1=shape[0])['values']

    def choose_conv_method(self,in1,in2,mode=None,measure=None):
        """Choose a vector method; measured calls also return native CPU seconds.

        Native cost estimates and timing choices may differ from SciPy's choices.
        """
        a,b=_pair(in1,in2,1)
        out=self._conv_call('signal_convolution','choose_conv_method_'+_suffix(a,b),
                           in1=a,in2=b,mode=mode,measure=measure,n_times1=2)
        selected=('direct','fft')[int(out['values'])]
        if measure:return selected,dict(zip(('direct','fft'),map(float,out['times'])))
        return selected
