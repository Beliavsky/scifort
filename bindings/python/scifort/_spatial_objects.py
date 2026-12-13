# SPDX-License-Identifier: MIT
"""Owned spatial results over generated handles; calculations remain native."""
from contextlib import ExitStack
import numpy as np
from ._spatial_transforms import _count, _finish, _real

OBJECT_GROUPS=('spatial_geometry_ownership','spatial_hull','spatial_halfspace',
               'spatial_voronoi','spatial_kdtree')


def _capacity(raw,name,*args,**options):
    method=getattr(raw,name)
    result=method(*args,**options)
    if result.status==9:
        sizes={key.replace('used_','n_',1):int(value) for key,value in result.outputs.items()
               if key.startswith('used_')}
        if sizes:
            result=method(*args,**options,**sizes)
    return _finish(result)


class _Owned:
    _components={}
    def __init__(self,interface,handle,label):
        self._interface,self._handle,self._label=interface,handle,label
        self._raw=interface._groups['spatial_'+label]

    @property
    def closed(self):
        return self._handle.closed

    @property
    def valid(self):
        return False if self.closed else bool(_finish(self._raw.valid(self._handle))['values'])

    def close(self):
        self._handle.close()

    def __enter__(self):
        if self.closed:
            raise ValueError('spatial object is closed')
        return self

    def __exit__(self,*args):
        self.close()

    def __copy__(self):
        raise TypeError('construct an independent spatial object explicitly')

    def __deepcopy__(self,memo):
        return self.__copy__()

    def __reduce_ex__(self,protocol):
        raise TypeError('native spatial owners cannot be pickled')

    def __getattr__(self,name):
        if name not in self._components:
            raise AttributeError(name)
        transpose,index=self._components[name]
        value=_capacity(self._raw,'get_'+name,self._handle)['values']
        if index:
            value=np.asarray(value)-1
        return value.T if transpose else value

    def __dir__(self):
        return sorted(set(super().__dir__())|set(self._components))


class ConvexHull(_Owned):
    """Copied 2D/3D hull geometry with zero-based indices and row-oriented facets."""
    _components={name:(name in ('simplices','neighbors','equations'),
                       name in ('vertices','simplices','neighbors'))
                 for name in ('points','vertices','simplices','neighbors','equations','area','volume','status')}


class HalfspaceIntersection(_Owned):
    """Copied bounded 2D/3D intersection and polar-hull geometry."""
    _components={name:(name in ('dual_facets','dual_equations'),
                       name in ('dual_facets','dual_vertices'))
                 for name in ('halfspaces','interior_point','intersections','dual_points',
                              'dual_facets','dual_vertices','dual_equations','dual_area','dual_volume','status')}


class SphericalVoronoi(_Owned):
    """Copied circular/spherical Voronoi geometry; region indices are zero-based."""
    _components={name:(name=='simplices',name in ('simplices','region_offsets','region_vertices'))
                 for name in ('points','vertices','center','radius','simplices','region_offsets',
                              'region_vertices','status')}

    @property
    def regions(self):
        offsets,indices=self.region_offsets,self.region_vertices
        return [indices[first:last].tolist() for first,last in zip(offsets[:-1],offsets[1:])]

    def region(self,index):
        index=_count(index)
        if index>=len(self.points):
            raise IndexError('generator index is outside the diagram')
        return _capacity(self._raw,'region',self._handle,index+1)['values']-1

    def calculate_areas(self):
        return _capacity(self._raw,'calculate_areas',self._handle)['values']

    def region_measures(self):
        """SciFort extension: measures per generator, including circular cells."""
        return _capacity(self._raw,'region_measures',self._handle)['values']


class KDTree(_Owned):
    """Copied native index; queries accept one coordinate vector at a time."""
    @property
    def n(self):
        return int(_finish(self._raw.get_size(self._handle))['values'])

    @property
    def m(self):
        return int(_finish(self._raw.get_dimensions(self._handle))['values'])

    @property
    def data(self):
        if self.closed:
            raise ValueError('spatial object is closed')
        return self._data.copy()

    @property
    def boxsize(self):
        if self.closed:
            raise ValueError('spatial object is closed')
        return self._box.copy() if isinstance(self._box,np.ndarray) else self._box

    def clone(self):
        """Rebuild an independent native value from the retained input copy."""
        if self.closed:
            raise ValueError('spatial object is closed')
        return self._interface.kd_tree(self._data,boxsize=self._box)

    def _other(self,other,context):
        if not isinstance(other,KDTree) or other._interface is not self._interface:
            raise TypeError('other tree belongs to another interface')
        if self.closed or other.closed:
            raise ValueError('spatial object is closed')
        return context.enter_context(other.clone()) if other is self else other

    def query(self,x,k=1,*,p=None,return_visited=False):
        """Return selected-norm distances and zero-based indices; 1<=k<=n."""
        count=_count(k)
        out=_finish(self._raw.query_distances(self._handle,_real(x,1),k=count,p=p,
                    n_indices1=count,n_distance1=count))
        distance,indices=out['distance'],out['indices']-1
        answer=(float(distance[0]),int(indices[0])) if count==1 else (distance,indices)
        return (*answer,int(out['visited'])) if return_visited else answer

    def nearest(self,x,*,p=None,return_visited=False):
        """SciFort extension: return only the nearest index and optional visit count."""
        out=_finish(self._raw.nearest(self._handle,_real(x,1),p=p))
        answer=int(out['values'])-1
        return (answer,int(out['visited'])) if return_visited else answer

    def query_ball_point(self,x,r,*,p=None,return_visited=False):
        out=_capacity(self._raw,'query_ball_point',self._handle,_real(x,1),r,p=p)
        answer=out['indices']-1
        return (answer,int(out['visited'])) if return_visited else answer

    def query_pairs(self,r,*,p=None,output_type='set',return_visited=False):
        if output_type not in ('set','ndarray'):
            raise ValueError('output_type must be set or ndarray')
        out=_capacity(self._raw,'query_pairs',self._handle,r,p=p)
        answer=out['pairs']-1
        if output_type=='set':
            answer={tuple(map(int,row)) for row in answer}
        return (answer,int(out['visited'])) if return_visited else answer

    def query_ball_tree(self,other,r,*,p=None,return_csr=False,return_visited=False):
        with ExitStack() as context:
            other=self._other(other,context)
            out=_capacity(self._raw,'query_ball_tree',self._handle,other._handle,r,p=p)
        offsets,indices=out['row_ptr']-1,out['indices']-1
        answer=((offsets,indices) if return_csr else
                [indices[first:last].tolist() for first,last in zip(offsets[:-1],offsets[1:])])
        return (answer,int(out['visited'])) if return_visited else answer

    def count_neighbors(self,other,r,*,p=None,weights=None,cumulative=None,return_visited=False):
        with ExitStack() as context:
            original_other=other
            other=self._other(other,context)
            radii=_real(r)
            if radii.ndim not in (0,1):
                raise ValueError('radius thresholds must be scalar or a vector')
            options=dict(p=p)
            if weights is not None:
                if isinstance(weights,tuple) and len(weights)==2:
                    first,second=weights
                elif original_other is self:
                    first=second=weights
                else:
                    raise TypeError('weights must be a pair for distinct trees')
                options.update(weights_self=None if first is None else _real(first,1).copy(),
                               weights_other=None if second is None else _real(second,1).copy())
            name=('weighted_' if weights is not None else '')+'count_neighbors_'
            if radii.ndim==0:
                out=_finish(getattr(self._raw,name+'scalar')(self._handle,other._handle,float(radii),**options))
            else:
                options.update(cumulative=cumulative,n_values1=len(radii))
                out=_finish(getattr(self._raw,name+'radii')(self._handle,other._handle,radii.copy(),**options))
        answer=out['values']
        return (answer,int(out['visited'])) if return_visited else answer

    def sparse_distance_matrix(self,other,max_distance,*,p=None,output_type='dict',return_visited=False):
        """Return a dictionary, or SciFort extension zero-based COO triplets."""
        if output_type not in ('dict','coo'):
            raise ValueError('output_type must be dict or coo')
        with ExitStack() as context:
            other=self._other(other,context)
            out=_capacity(self._raw,'sparse_distance_matrix',self._handle,other._handle,max_distance,p=p)
        row,column,distance=out['row']-1,out['column']-1,out['distance']
        answer=({(int(i),int(j)):float(v) for i,j,v in zip(row,column,distance)}
                if output_type=='dict' else (row,column,distance))
        return (answer,int(out['visited'])) if return_visited else answer


class SpatialObjects:
    def __init__(self,groups):
        self._groups=groups

    def _new(self,label,kind,method,*args,**options):
        if any(group not in self._groups for group in ('spatial_geometry_ownership','spatial_'+label)):
            raise RuntimeError('the owned spatial interfaces were not supplied')
        owner=self._groups['spatial_geometry_ownership']
        handle=_finish(getattr(owner,label+'_create')())['handle']
        try:
            _finish(getattr(self._groups['spatial_'+label],method)(*args,destination=handle,**options))
            return kind(self,handle,label)
        except Exception:
            handle.close()
            raise

    def convex_hull(self,points):
        return self._new('hull',ConvexHull,'from_points',_real(points,2).copy())

    def halfspace_intersection(self,halfspaces,interior_point):
        return self._new('halfspace',HalfspaceIntersection,'from_halfspaces',
                         _real(halfspaces,2).copy(),_real(interior_point,1).copy())

    def spherical_voronoi(self,points,*,radius=None,center=None,threshold=None):
        return self._new('voronoi',SphericalVoronoi,'from_points',_real(points,2).copy(),
                         radius=radius,center=None if center is None else _real(center,1).copy(),threshold=threshold)

    def kd_tree(self,points,*,boxsize=None):
        points=_real(points,2).copy()
        if boxsize is not None and np.ndim(boxsize)==0:
            method='from_points_scalar_box'
            box=boxsize
        else:
            method='from_points'
            box=None if boxsize is None else _real(boxsize,1).copy()
        value=self._new('kdtree',KDTree,method,points,boxsize=box)
        value._data,value._box=points,box
        return value
