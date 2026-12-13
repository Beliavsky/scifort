# SPDX-License-Identifier: MIT
"""NumPy conventions for generated native clustering interfaces."""
from __future__ import annotations
from dataclasses import dataclass
from math import isqrt
import warnings
import numpy as np
from ._signal_arrays import numeric
from ._filter_design import _count, _flag
from ._ndimage_regions import _ints

CLUSTER_GROUPS=('cluster_vq','cluster_hierarchy')


def _real(value,name,rank=None):
    value=numeric(value,name,maximum_rank=2)
    if np.iscomplexobj(value):raise TypeError(name+' must be real')
    if rank is not None and value.ndim!=rank:raise ValueError(name+' has the wrong rank')
    return value


def _indices(value,name):
    value=_ints(np.atleast_1d(value),name)
    if value.ndim!=1:raise ValueError(name+' must be a vector')
    return value


def _finish(result,name):
    if result.status:raise ValueError('native '+name+' failed: status '+str(result.status))
    if result.outputs.get('native_code',0):
        raise ValueError('native '+name+' failed: completion '+str(result.outputs['native_code']))
    return result.outputs


def _used(outputs,name):
    value=outputs[name]
    if not isinstance(value,np.ndarray):return value
    shape=tuple(int(outputs['used_'+name+str(j)]) for j in range(1,value.ndim+1))
    return value[tuple(slice(0,n) for n in shape)].copy()


def _z(value):
    value=np.array(_real(value,'Z',2),order='F',copy=True)
    if value.shape[1]>=2:value[:,:2]+=1
    return value


def _linkage_result(value):
    value=value.copy()
    value[:,:2]-=1
    return value


def _condensed_rows(size):
    n=(1+isqrt(1+8*size))//2
    if n*(n-1)//2!=size:raise ValueError('condensed distance length must be triangular')
    return n-1


class VectorQuantization:
    """Whitening, nearest-center assignment and explicitly seeded native k-means."""
    def __init__(self,raw):self._raw=raw

    def whiten(self,obs):
        obs=_real(obs,'obs');method='whiten_vector' if obs.ndim==1 else 'whiten_matrix'
        return _finish(getattr(self._raw,method)(obs),'whiten')['values']

    def vq(self,obs,code_book):
        obs=_real(obs,'obs');code_book=_real(code_book,'code_book',obs.ndim)
        method='vq_vector' if obs.ndim==1 else 'vq_matrix'
        out=_finish(getattr(self._raw,method)(obs,code_book,n_labels1=len(obs),n_distances1=len(obs)),'vq')
        return _used(out,'labels')-1,_used(out,'distances')

    def kmeans2(self,data,k,iter=10,minit='random',missing='warn',*,state=None):
        """Fixed Lloyd updates; scalar k requires a caller-owned native RNG state."""
        data=_real(data,'data');vector=data.ndim==1
        options=dict(iterations=_count(iter,'iter',minimum=1),missing=missing)
        if np.ndim(k)==0:
            k=_count(k,'k',minimum=1,maximum=len(data))
            if state is None:raise TypeError('count initialization requires an explicit state')
            options.update(k=k,state=state,init=minit)
            method='kmeans2_vector_count' if vector else 'kmeans2_count'
        else:
            initial=_real(k,'k',data.ndim);k=len(initial);options['initial']=initial
            method='kmeans2_vector_initial' if vector else 'kmeans2_matrix'
        options.update(n_centroids1=k,n_labels1=len(data))
        if not vector:options['n_centroids2']=data.shape[1]
        result=getattr(self._raw,method)(obs=data,**options)
        if not result.status and result.outputs.get('native_code')==2 and missing=='warn':
            warnings.warn('empty cluster encountered; its previous center is retained',RuntimeWarning,stacklevel=2)
            out=result.outputs
        else:out=_finish(result,'kmeans2')
        return _used(out,'centroids'),_used(out,'labels')-1

    def kmeans(self,obs,k_or_guess,iter=20,thresh=1.e-5,*,state=None,max_iterations=None):
        """Converge native Lloyd updates; max_iterations is a SciFort extension."""
        obs=_real(obs,'obs');vector=obs.ndim==1
        options=dict(threshold=thresh,max_iterations=max_iterations)
        if np.ndim(k_or_guess)==0:
            k=_count(k_or_guess,'k_or_guess',minimum=1,maximum=len(obs))
            if state is None:raise TypeError('count initialization requires an explicit state')
            options.update(k=k,state=state,restarts=_count(iter,'iter',minimum=1))
            method='kmeans_vector_count' if vector else 'kmeans_count'
        else:
            initial=_real(k_or_guess,'k_or_guess',obs.ndim);k=len(initial);options['initial']=initial
            method='kmeans_vector_initial' if vector else 'kmeans_matrix'
        options['n_centroids1']=k
        if not vector:options['n_centroids2']=obs.shape[1]
        out=_finish(getattr(self._raw,method)(obs=obs,**options),'kmeans')
        return _used(out,'centroids'),float(out['distortion'])


@dataclass(eq=False)
class ClusterNode:
    """Copied tree node with zero-based IDs and optional parent/child references."""
    id:int
    dist:float=0.
    count:int=1
    left:ClusterNode|None=None
    right:ClusterNode|None=None
    parent:ClusterNode|None=None

    def get_id(self):return self.id
    def get_left(self):return self.left
    def get_right(self):return self.right
    def get_count(self):return self.count
    def is_leaf(self):return self.left is None and self.right is None

    def pre_order(self,func=lambda node:node.id):
        result=[];stack=[self]
        while stack:
            node=stack.pop()
            if node.is_leaf():result.append(func(node))
            else:
                if node.right is not None:stack.append(node.right)
                if node.left is not None:stack.append(node.left)
        return result


class Hierarchy:
    """Native hierarchical clustering with SciPy's zero-based tree conventions."""
    def __init__(self,raw):self._raw=raw

    def _values(self,name,options,shape=None):
        if shape is not None:
            options.update({'n_values'+str(j):_count(n,'output extent') for j,n in enumerate(shape,1)})
        return _used(_finish(getattr(self._raw,name)(**options),name),'values') if shape is not None else _finish(getattr(self._raw,name)(**options),name)['values']

    def linkage(self,y,method='single',metric='euclidean',optimal_ordering=False):
        y=_real(y,'y');options=dict(method=method,optimal_ordering=_flag(optimal_ordering,'optimal_ordering'))
        if y.ndim==1:
            options['y']=y;name='linkage_condensed';rows=_condensed_rows(len(y))
        else:options.update(x=y,metric=metric);name='linkage_observations';rows=max(0,len(y)-1)
        return _linkage_result(self._values(name,options,(rows,4)))

    def _shortcut(self,name,y,metric,optimal_ordering):
        y=_real(y,'y');options=dict(optimal_ordering=_flag(optimal_ordering,'optimal_ordering'))
        if y.ndim==1:options['y']=y;rows=_condensed_rows(len(y));name+='_condensed'
        else:options.update(x=y,metric=metric);rows=max(0,len(y)-1);name+='_observations'
        return _linkage_result(self._values(name,options,(rows,4)))

    def single(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('single',y,metric,optimal_ordering)
    def complete(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('complete',y,metric,optimal_ordering)
    def average(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('average',y,metric,optimal_ordering)
    def weighted(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('weighted',y,metric,optimal_ordering)
    def centroid(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('centroid',y,metric,optimal_ordering)
    def median(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('median',y,metric,optimal_ordering)
    def ward(self,y,metric='euclidean',optimal_ordering=False):return self._shortcut('ward',y,metric,optimal_ordering)

    def fcluster(self,Z,t,criterion='inconsistent',depth=2,R=None,monocrit=None):
        z=_z(Z);integer=isinstance(t,(int,np.integer)) and not isinstance(t,(bool,np.bool_)) and np.iinfo(np.intc).min<=int(t)<=np.iinfo(np.intc).max
        name='fcluster_integer' if integer else 'fcluster_real'
        return self._values(name,dict(z=z,threshold=t,criterion=criterion,depth=depth,
            r=None if R is None else _real(R,'R',2),monocrit=None if monocrit is None else _real(monocrit,'monocrit',1)),(len(z)+1,))

    def fclusterdata(self,X,t,criterion='inconsistent',metric='euclidean',depth=2,method='single',R=None):
        x=_real(X,'X',2);integer=isinstance(t,(int,np.integer)) and not isinstance(t,(bool,np.bool_)) and np.iinfo(np.intc).min<=int(t)<=np.iinfo(np.intc).max
        name='fclusterdata_integer' if integer else 'fclusterdata_real'
        return self._values(name,dict(x=x,threshold=t,criterion=criterion,metric=metric,depth=depth,
            method=method,r=None if R is None else _real(R,'R',2)),(len(x),))

    def _flat(self,name,Z,**options):
        z=_z(Z);options['z']=z
        return self._values(name,options,(len(z)+1,))

    def fcluster_distance(self,Z,threshold):return self._flat('fcluster_distance',Z,threshold=threshold)
    def fcluster_maxclust(self,Z,max_clusters):return self._flat('fcluster_maxclust',Z,max_clusters=max_clusters)
    def fcluster_monocrit(self,Z,criterion,threshold):return self._flat('fcluster_monocrit',Z,criterion=_real(criterion,'criterion',1),threshold=threshold)
    def fcluster_maxclust_monocrit(self,Z,criterion,max_clusters):return self._flat('fcluster_maxclust_monocrit',Z,criterion=_real(criterion,'criterion',1),max_clusters=max_clusters)
    def fcluster_inconsistent(self,Z,threshold,depth=2,R=None):return self._flat('fcluster_inconsistent',Z,threshold=threshold,depth=depth,r=None if R is None else _real(R,'R',2))

    def cophenet(self,Z,Y=None):
        z=_z(Z);n=len(z)+1
        values=self._values('cophenetic_distances',dict(z=z),(n*(n-1)//2,))
        if Y is None:return values
        correlation=self._values('cophenetic_correlation',dict(z=z,y=_real(Y,'Y',1)))
        return float(correlation),values

    def cophenetic_distances(self,Z):return self.cophenet(Z)
    def cophenetic_correlation(self,Z,Y):
        return float(self._values('cophenetic_correlation',dict(z=_z(Z),y=_real(Y,'Y',1))))

    def leaves_list(self,Z):
        z=_z(Z)
        return self._values('leaves_list',dict(z=z),(len(z)+1,))-1

    def inconsistent(self,Z,d=2):
        z=_z(Z)
        return self._values('inconsistent',dict(z=z,depth=d),(len(z),4))

    def maxdists(self,Z):
        z=_z(Z);return self._values('maxdists',dict(z=z),(len(z),))

    def maxinconsts(self,Z,R):
        z=_z(Z);return self._values('maxinconsts',dict(z=z,r=_real(R,'R',2)),(len(z),))

    def maxRstat(self,Z,R,i):
        z=_z(Z)
        return self._values('maxrstat',dict(z=z,r=_real(R,'R',2),column=_count(i,'i',maximum=3)+1),(len(z),))

    maxrstat=maxRstat

    def cut_tree(self,Z,n_clusters=None,height=None):
        z=_z(Z);n=len(z)+1
        counts=None if n_clusters is None else _indices(n_clusters,'n_clusters')
        heights=None if height is None else _real(np.atleast_1d(height),'height',1)
        cols=n if counts is None and heights is None else len(counts) if counts is not None else len(heights)
        return self._values('cut_tree',dict(z=z,n_clusters=counts,height=heights),(n,cols))-1

    def optimal_leaf_ordering(self,Z,y,metric='euclidean'):
        z=_z(Z);y=_real(y,'y');options=dict(z=z)
        if y.ndim==1:options['y']=y;name='optimal_leaf_ordering_condensed'
        else:options.update(x=y,metric=metric);name='optimal_leaf_ordering_observations'
        return _linkage_result(self._values(name,options,(len(z),4)))

    def to_tree(self,Z,rd=False):
        rd=_flag(rd,'rd')
        z=_z(Z);count=_count(2*(len(z)+1)-1,'node count',minimum=1)
        options={'n_'+name+'1':count for name in ('id','left','right','parent','count','distance')}
        out=_finish(self._raw.to_tree(z,**options),'to_tree');used=int(out['nodes_used'])
        nodes=[ClusterNode(int(out['id'][i])-1,float(out['distance'][i]),int(out['count'][i])) for i in range(used)]
        for i,node in enumerate(nodes):
            for field in ('left','right','parent'):
                index=int(out[field][i]);setattr(node,field,None if index==0 else nodes[index-1])
        root=nodes[-1]
        return (root,nodes) if rd else root

    def leaders(self,Z,T):
        z=_z(Z);value=self._values('leaders',dict(z=z,labels=_indices(T,'T')),(len(z)+1,2))
        return value[:,0]-1,value[:,1]

    def correspond(self,Z,Y):return bool(self._values('correspond',dict(z=_z(Z),y=_real(Y,'Y',1))))
    def is_monotonic(self,Z):return bool(self._values('is_monotonic',dict(z=_z(Z))))
    def num_obs_linkage(self,Z):return int(self._values('num_obs_linkage',dict(z=_z(Z))))
    def is_isomorphic(self,T1,T2):return bool(self._values('is_isomorphic',dict(labels1=_indices(T1,'T1'),labels2=_indices(T2,'T2'))))

    def _validate(self,name,value,warning,throw,label):
        warning=_flag(warning,'warning');throw=_flag(throw,'throw')
        try:options=dict(z=_z(value)) if name=='is_valid_linkage' else dict(r=_real(value,'R',2))
        except (TypeError,ValueError):valid=False
        else:valid=bool(self._values(name,options))
        if not valid:
            message=(str(label)+': ' if label is not None else '')+'invalid '+name.removeprefix('is_valid_')
            if throw:raise ValueError(message)
            if warning:warnings.warn(message,RuntimeWarning,stacklevel=3)
        return valid

    def is_valid_linkage(self,Z,warning=False,throw=False,name=None):return self._validate('is_valid_linkage',Z,warning,throw,name)
    def is_valid_im(self,R,warning=False,throw=False,name=None):return self._validate('is_valid_im',R,warning,throw,name)

    def to_mlab_linkage(self,Z):
        z=_z(Z);return self._values('to_mlab_linkage',dict(z=z),(len(z),3))

    def from_mlab_linkage(self,Z):
        z=_real(Z,'Z',2);return _linkage_result(self._values('from_mlab_linkage',dict(mlab=z),(len(z),4)))

    def dendrogram(self,Z,*,count_sort=False,distance_sort=False,no_plot=True):
        if not _flag(no_plot,'no_plot'):raise ValueError('native dendrogram returns geometry; no_plot must be true')
        def order(value):
            if value is None:return 'none'
            if isinstance(value,(bool,np.bool_)):return 'ascending' if value else 'none'
            return value
        z=_z(Z);n=len(z)+1
        out=_finish(self._raw.dendrogram(z,count_sort=order(count_sort),distance_sort=order(distance_sort),
            n_leaves1=n,n_icoord1=len(z),n_icoord2=4,n_dcoord1=len(z),n_dcoord2=4),'dendrogram')
        leaves=out['leaves'][:int(out['used_leaves1'])]-1
        return dict(leaves=leaves.tolist(),icoord=out['icoord'][:len(z),:4].tolist(),
                    dcoord=out['dcoord'][:len(z),:4].tolist())


class Clustering:
    """SciPy-style clustering namespaces backed by generated C interfaces."""
    def __init__(self,groups):
        self.vq=VectorQuantization(groups['cluster_vq'])
        self.hierarchy=Hierarchy(groups['cluster_hierarchy'])
