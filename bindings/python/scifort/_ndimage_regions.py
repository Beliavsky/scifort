# SPDX-License-Identifier: MIT
"""NumPy conventions for generated native image-region and morphology methods."""
import numpy as np
from ._filter_design import _count, _flag
from ._signal_arrays import numeric, axis as resolve_axis

REGION_GROUPS=('ndimage_chamfer','ndimage_distance','ndimage_measurements',
               'ndimage_morphology','ndimage_watershed')


def _ints(value,name):
    value=np.asarray(value)
    if value.dtype.kind not in 'biu' and value.size:
        raise TypeError(name+' must contain integers')
    limits=np.iinfo(np.intc)
    if value.size and (int(value.min())<limits.min or int(value.max())>limits.max):
        raise OverflowError(name+' exceeds the native integer range')
    return np.array(value,dtype=np.intc,order='F',copy=True)


def _int(value,name):
    result=_ints(value,name)
    if result.ndim:raise ValueError(name+' must be scalar')
    return int(result)


def _real_image(value,name='x'):
    result=numeric(value,name)
    if np.iscomplexobj(result):raise TypeError(name+' must be real')
    return result


def _mask(value,name='x'):
    value=np.asarray(value)
    if not 1<=value.ndim<=15 or value.dtype.kind not in 'biuf':
        raise TypeError(name+' must be a numeric or boolean array of rank 1..15')
    return np.array(value!=0,dtype=bool,order='F',copy=True)


def _flat(value):return np.array(value.ravel(order='F'),copy=True)
def _dims(shape):return np.array(shape,np.intc)
def _size(shape):return int(np.prod(shape,dtype=object))


def _array(options,name,value,boolean=False):
    if value is None:
        options[name]=None;options[name+'_shape']=np.empty(0,np.intc)
    else:
        options[name]=_flat(value.astype(np.intc) if boolean else value)
        options[name+'_shape']=_dims(value.shape)


def _out(options,name,shape):
    options[name+'_shape']=_dims(shape);options['n_'+name]=_size(shape)


def _origin(value,n,name='origin'):
    if value is None:return None
    value=_ints(value,name)
    if value.ndim==0:return np.full(n,int(value),np.intc)
    if value.shape!=(n,):raise ValueError(name+' needs one entry per selected axis')
    return value


def _border(value):
    value=np.asarray(value)
    if value.ndim or value.dtype.kind not in 'biu':raise TypeError('border_value must be an integer or boolean')
    return bool(value)


def _axes(value,d):
    if value is None:return None
    value=np.asarray(value)
    if value.ndim!=1 or value.size and value.dtype.kind not in 'iu':
        raise TypeError('axes must be a vector of integers')
    return np.array([resolve_axis(a,d)+1 for a in value],np.intc)


def _footprint(value,q):
    if value is None:return None
    value=_mask(value,'structure')
    if value.ndim!=q:raise ValueError('structure rank must equal the selected-axis count')
    return value


def _selection(x,labels,index):
    if labels is None:
        labels=np.ones(x.shape,np.intc);index=np.array([1],np.intc);scalar=True
    else:
        labels=_ints(labels,'labels')
        if labels.shape!=x.shape:raise ValueError('labels must have the image shape')
        if index is None:
            labels=(labels>0).astype(np.intc);index=np.array([1],np.intc);scalar=True
        else:
            index=_ints(index,'index');scalar=index.ndim==0
            if index.ndim>1:raise ValueError('index must be scalar or a vector')
            index=np.atleast_1d(index)
    return labels,index,scalar


def _position(value,scalar):
    points=[tuple(int(c)-1 for c in value[:,j]) for j in range(value.shape[1])]
    return points[0] if scalar else points


class RegionOperations:
    """Image conveniences backed by reviewed generated groups; numerical work stays native."""

    def _measure_values(self,name,x,labels,index,output='values'):
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index)
        options=dict(index=index,**{'n_'+output+'1':index.size})
        _array(options,'x',x);_array(options,'labels',labels)
        values=self._call('ndimage_measurements',name,**options)[output]
        return values[0].item() if scalar else values.copy()

    def sum_labels(self,x,labels=None,index=None):
        return self._measure_values('sum_labels',x,labels,index,'totals')

    sum=sum_labels

    def mean(self,x,labels=None,index=None):
        return self._measure_values('mean_labels',x,labels,index)

    def variance(self,x,labels=None,index=None):
        return self._measure_values('variance_labels',x,labels,index)

    def standard_deviation(self,x,labels=None,index=None):
        return self._measure_values('standard_deviation_labels',x,labels,index)

    def minimum(self,x,labels=None,index=None):
        return self._measure_values('minimum_labels',x,labels,index)

    def maximum(self,x,labels=None,index=None):
        return self._measure_values('maximum_labels',x,labels,index)

    def count_labels(self,labels,index):
        """SciFort extension: count pixels for explicit integer label selections."""
        labels=_ints(labels,'labels');index=_ints(index,'index');scalar=index.ndim==0
        if not 1<=labels.ndim<=15 or index.ndim>1:raise ValueError('invalid label or index rank')
        index=np.atleast_1d(index);options=dict(index=index,n_counts1=index.size)
        _array(options,'labels',labels)
        values=self._call('ndimage_measurements','count_labels',**options)['counts']
        return int(values[0]) if scalar else values.copy()

    def center_of_mass(self,x,labels=None,index=None):
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index)
        options=dict(index=index,n_centers1=x.ndim,n_centers2=index.size)
        _array(options,'x',x);_array(options,'labels',labels)
        centers=self._call('ndimage_measurements','center_of_mass',**options)['centers']-1.
        result=[tuple(float(c) for c in centers[:,j]) for j in range(index.size)]
        return result[0] if scalar else result

    def _positions(self,name,x,labels,index):
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index)
        options=dict(index=index,n_positions1=x.ndim,n_positions2=index.size)
        _array(options,'x',x);_array(options,'labels',labels)
        return _position(self._call('ndimage_measurements',name,**options)['positions'],scalar)

    def minimum_position(self,x,labels=None,index=None):
        return self._positions('minimum_position',x,labels,index)

    def maximum_position(self,x,labels=None,index=None):
        return self._positions('maximum_position',x,labels,index)

    def extrema(self,x,labels=None,index=None):
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index);d=x.ndim;k=index.size
        options=dict(index=index,n_minimums1=k,n_maximums1=k,
            n_min_positions1=d,n_min_positions2=k,n_max_positions1=d,n_max_positions2=k)
        _array(options,'x',x);_array(options,'labels',labels)
        out=self._call('ndimage_measurements','extrema_labels',**options)
        lo=out['minimums'][0].item() if scalar else out['minimums'].copy()
        hi=out['maximums'][0].item() if scalar else out['maximums'].copy()
        return lo,hi,_position(out['min_positions'],scalar),_position(out['max_positions'],scalar)

    def histogram(self,x,min,max,bins,labels=None,index=None):
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index)
        options=dict(index=index,low=min,high=max,n_histograms1=_count(bins,'bins',minimum=1),
                     n_histograms2=index.size)
        _array(options,'x',x);_array(options,'labels',labels)
        hist=self._call('ndimage_measurements','histogram_labels',**options)['histograms']
        options=dict(index=index,n_counts1=index.size);_array(options,'labels',labels)
        counts=self._call('ndimage_measurements','count_labels',**options)['counts']
        if scalar:return hist[:,0].astype(np.intp) if counts[0] else None
        result=np.empty(index.size,object)
        for j in range(index.size):result[j]=hist[:,j].astype(np.intp) if counts[j] else None
        return result

    def labeled_comprehension(self,x,labels,index,func,default=0.):
        """Reduce real-valued regions in C point order; missing labels use default."""
        if not callable(func):raise TypeError('func must be callable')
        x=_real_image(x);labels,index,scalar=_selection(x,labels,index)
        options=dict(index=index,func=func,default=default,n_values1=index.size)
        _array(options,'x',x);_array(options,'labels',labels)
        values=self._call('ndimage_measurements','labeled_comprehension',**options)['values']
        return values[0].item() if scalar else values.copy()

    def bounding_boxes(self,labels,index):
        """SciFort extension: slices for selected signed label IDs; missing IDs return None."""
        labels=_ints(labels,'labels');index=_ints(index,'index');scalar=index.ndim==0
        if not 1<=labels.ndim<=15 or index.ndim>1:raise ValueError('invalid label or index rank')
        index=np.atleast_1d(index);d=labels.ndim;k=index.size
        options=dict(index=index,n_lower1=d,n_lower2=k,n_upper1=d,n_upper2=k)
        _array(options,'labels',labels)
        out=self._call('ndimage_measurements','bounding_boxes',**options)
        result=self._slices(out['lower'],out['upper'])
        return result[0] if scalar else result

    @staticmethod
    def _slices(lower,upper):
        return [None if np.all(lower[:,j]==0) else tuple(slice(int(a)-1,int(b))
                for a,b in zip(lower[:,j],upper[:,j])) for j in range(lower.shape[1])]

    def find_objects(self,labels,max_label=0):
        labels=_ints(labels,'labels')
        if not 1<=labels.ndim<=15:raise ValueError('labels need rank 1..15')
        k=_int(max_label,'max_label')
        if k<1:k=max(0,int(labels.max())) if labels.size else 0
        d=labels.ndim;options=dict(n_lower1=d,n_lower2=k,n_upper1=d,n_upper2=k)
        _array(options,'labels',labels)
        out=self._call('ndimage_measurements','find_objects',**options)
        return self._slices(out['lower'],out['upper'])

    def value_indices(self,x,ignore_value=None):
        x=_ints(x,'x')
        if not 1<=x.ndim<=15:raise ValueError('x needs rank 1..15')
        n=x.size;d=x.ndim
        options=dict(ignore_value=ignore_value,n_values1=n,n_starts1=n+1,n_coordinates1=d,n_coordinates2=n)
        _array(options,'x',x)
        out=self._call('ndimage_measurements','value_indices',**options)
        k=int(out['values_used1']);m=int(out['coordinates_used2'])
        coordinates=out['coordinates'][:d,:m]-1;starts=out['starts'][:k+1]-1
        return {int(out['values'][j]):tuple(coordinates[i,starts[j]:starts[j+1]].copy() for i in range(d))
                for j in range(k)}

    def _binary(self,name,x,structure=None,axes=None,origin=None,mask=None,**options):
        x=_mask(x);axes=_axes(axes,x.ndim);q=x.ndim if axes is None else axes.size
        options.update(axes=axes);_array(options,'x',x,True);_out(options,'y',x.shape)
        _array(options,'structure',_footprint(structure,q),True)
        if name in ('binary_dilation','binary_erosion','binary_opening','binary_closing'):
            options['origin']=_origin(origin,q)
            mask=None if mask is None else _mask(mask,'mask')
            _array(options,'mask',mask,True)
        elif name=='binary_propagation':
            mask=np.ones(x.shape,bool) if mask is None else _mask(mask,'mask')
            _array(options,'mask',mask,True)
        out=self._call('ndimage_morphology',name,**options)['y']
        return out.reshape(x.shape,order='F').copy()

    def binary_dilation(self,x,structure=None,iterations=1,mask=None,border_value=0,origin=0,*,axes=None,connectivity=None):
        return self._binary('binary_dilation',x,structure,axes,origin,mask,
            iterations=_int(iterations,'iterations'),border_value=_border(border_value),connectivity=connectivity)

    def binary_erosion(self,x,structure=None,iterations=1,mask=None,border_value=0,origin=0,*,axes=None,connectivity=None):
        return self._binary('binary_erosion',x,structure,axes,origin,mask,
            iterations=_int(iterations,'iterations'),border_value=_border(border_value),connectivity=connectivity)

    def binary_opening(self,x,structure=None,iterations=1,mask=None,border_value=0,origin=0,*,axes=None,connectivity=None):
        return self._binary('binary_opening',x,structure,axes,origin,mask,
            iterations=_int(iterations,'iterations'),border_value=_border(border_value),connectivity=connectivity)

    def binary_closing(self,x,structure=None,iterations=1,mask=None,border_value=0,origin=0,*,axes=None,connectivity=None):
        return self._binary('binary_closing',x,structure,axes,origin,mask,
            iterations=_int(iterations,'iterations'),border_value=_border(border_value),connectivity=connectivity)

    def binary_fill_holes(self,x,structure=None,*,axes=None,connectivity=None):
        return self._binary('binary_fill_holes',x,structure,axes,connectivity=connectivity)

    def binary_propagation(self,x,structure=None,mask=None,*,axes=None,connectivity=None):
        return self._binary('binary_propagation',x,structure,axes,mask=mask,connectivity=connectivity)

    def binary_hit_or_miss(self,x,structure1=None,structure2=None,origin1=0,origin2=None):
        x=_mask(x);options=dict(origin1=_origin(origin1,x.ndim),origin2=_origin(origin2,x.ndim,'origin2'))
        _array(options,'x',x,True);_out(options,'y',x.shape)
        for n,s in (('structure1',structure1),('structure2',structure2)):
            _array(options,n,_footprint(s,x.ndim),True)
        return self._call('ndimage_morphology','binary_hit_or_miss',**options)['y'].reshape(x.shape,order='F').copy()

    def label(self,x,structure=None,*,axes=None,connectivity=None):
        x=np.asarray(x)
        if not 1<=x.ndim<=15 or x.dtype.kind not in 'biuf':raise TypeError('x must be a real numeric image')
        if x.dtype.kind=='b':category='logical';x=_mask(x)
        elif x.dtype.kind in 'iu':
            limits=np.iinfo(np.intc)
            if x.size and (int(x.min())<limits.min or int(x.max())>limits.max):category='logical';x=_mask(x)
            else:category='integer';x=_ints(x,'x')
        else:category='real';x=_real_image(x)
        axes=_axes(axes,x.ndim);q=x.ndim if axes is None else axes.size
        options=dict(axes=axes,connectivity=connectivity);_array(options,'x',x,category=='logical')
        _array(options,'structure',_footprint(structure,q),True);_out(options,'y',x.shape)
        out=self._call('ndimage_morphology','label_'+category,**options)
        labels=out['y'].reshape(x.shape,order='F').copy();count=int(out['num_features'])
        if count>1:
            first=np.full(count+1,labels.size,np.intp)
            np.minimum.at(first,labels.ravel(order='C'),np.arange(labels.size,dtype=np.intp))
            mapping=np.empty(count+1,np.intc);mapping[0]=0
            mapping[np.argsort(first[1:],kind='stable')+1]=np.arange(1,count+1,dtype=np.intc)
            labels=mapping[labels]
        return labels,count

    def generate_binary_structure(self,rank,connectivity=1):
        rank=_count(rank,'rank',minimum=1,maximum=15);shape=(3,)*rank
        options=dict(connectivity=_int(connectivity,'connectivity'));_out(options,'structure',shape)
        return self._call('ndimage_morphology','generate_binary_structure',**options)['structure'].reshape(shape,order='F').copy()

    def iterate_structure(self,structure,iterations,origin=None):
        structure=_mask(structure,'structure');iterations=_int(iterations,'iterations')
        shape=tuple((s-1)*max(iterations,1)+1 for s in structure.shape)
        if _size(shape)>20000000:raise ValueError('iterated structure exceeds the native resource limit')
        options=dict(iterations=iterations,origin=_origin(origin,structure.ndim),
            want_new_origin=int(origin is not None),n_new_origin1=structure.ndim if origin is not None else 0)
        _array(options,'structure',structure,True);_out(options,'expanded',shape)
        out=self._call('ndimage_morphology','iterate_structure',**options)
        result=out['expanded'].reshape(shape,order='F').copy()
        return result if origin is None else (result,out['new_origin'].copy())

    def _distance(self,group,name,x,return_distances=True,return_indices=False,**options):
        x=_mask(x);distances=_flag(return_distances,'return_distances');indices=_flag(return_indices,'return_indices')
        if not distances and not indices:raise ValueError('at least one result must be requested')
        options.update(want_feature_indices=int(indices),n_feature_indices1=x.ndim if indices else 0,
                       n_feature_indices2=x.size if indices else 0)
        _array(options,'x',x,True);_out(options,'y',x.shape)
        out=self._call(group,name,**options);values=out['y'].reshape(x.shape,order='F').copy()
        if indices:
            sites=(out['feature_indices']-1).reshape((x.ndim,*x.shape),order='F').copy()
            return (values,sites) if distances else sites
        return values

    @staticmethod
    def _sampling(value,d):
        if value is None:return None
        value=np.asarray(value)
        if value.dtype.kind not in 'biuf':raise TypeError('sampling must be real')
        if value.ndim==0:return np.full(d,float(value))
        if value.shape!=(d,):raise ValueError('sampling needs one value per axis')
        return value.astype(float)

    def distance_transform_edt(self,x,sampling=None,return_distances=True,return_indices=False):
        return self._distance('ndimage_distance','distance_transform_edt',x,return_distances,return_indices,
            sampling=self._sampling(sampling,np.ndim(x)))

    def distance_transform_bf(self,x,metric='euclidean',sampling=None,return_distances=True,return_indices=False):
        return self._distance('ndimage_distance','distance_transform_bf',x,return_distances,return_indices,
            metric=metric,sampling=self._sampling(sampling,np.ndim(x)))

    def distance_transform_cdt(self,x,metric='chessboard',return_distances=True,return_indices=False,*,axis_weights=None):
        """Discrete distances; per-axis taxicab weights are a SciFort extension."""
        weights=None if axis_weights is None else _origin(axis_weights,np.ndim(x),'axis_weights')
        return self._distance('ndimage_chamfer','distance_transform_cdt',x,return_distances,return_indices,
            metric=metric,axis_weights=weights)

    def distance_transform_weighted_cdt(self,x,weights,return_indices=False):
        """SciFort extension: directed shortest-path costs from an integer stencil."""
        options={};weights=_ints(weights,'weights');_array(options,'weights',weights)
        return self._distance('ndimage_chamfer','distance_transform_weighted_cdt',x,True,return_indices,**options)

    def watershed_ift(self,x,markers,structure=None,*,legacy_linear_bounds=False):
        x=_ints(x,'x');markers=_ints(markers,'markers')
        if not 1<=x.ndim<=15 or markers.shape!=x.shape:raise ValueError('markers must have the image shape')
        options=dict(legacy_linear_bounds=_flag(legacy_linear_bounds,'legacy_linear_bounds'))
        _array(options,'x',x);_array(options,'markers',markers)
        _array(options,'structure',_footprint(structure,x.ndim),True);_out(options,'y',x.shape)
        return self._call('ndimage_watershed','watershed_ift',**options)['y'].reshape(x.shape,order='F').copy()
