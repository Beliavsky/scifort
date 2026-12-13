# SPDX-License-Identifier: MIT
"""Owned hull/polytope/Voronoi providers, copied components and capacities."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from contextlib import redirect_stdout
import copy
import io
import pickle
import re
import shutil
from types import SimpleNamespace
import unittest
import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection, SphericalVoronoi
from scifort import _generated
from scifort._spatial_objects import SpatialObjects
from scifort.spatial import Spatial
import test_quadrature_c_api as fixture

GROUPS=('spatial_geometry_ownership','spatial_hull','spatial_halfspace','spatial_voronoi','spatial_kdtree')


class OwnedGeometryTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label='owned-geometry-c-api'

    @classmethod
    def setUpClass(cls):
        fixture.QuadratureTests.setUpClass.__func__(cls)
        cls.raw={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.owner=cls.raw[GROUPS[0]]
        cls.objects=SpatialObjects(cls.raw)
        cls.spatial=Spatial(object())
        cls.spatial._objects=cls.objects

    def handle(self,label):
        result=getattr(self.owner,label+'_create')()
        self.assertEqual(result.status,0)
        handle=result.outputs['handle'];self.addCleanup(handle.close)
        return handle

    def result(self,raw,name,*args,**kwargs):
        result=getattr(raw,name)(*args,**kwargs)
        self.assertEqual(result.status,0,(name,result.status))
        return result.outputs

    def read(self,raw,name,handle,*args):
        method=getattr(raw,name);result=method(handle,*args)
        if result.status==9:
            dims={key.replace('used_values','n_values'):int(value)
                  for key,value in result.outputs.items() if key.startswith('used_values')}
            self.assertTrue(dims,(name,result.outputs))
            result=method(handle,*args,**dims)
        self.assertEqual(result.status,0,(name,result.status))
        return result.outputs['values']

    def bounded(self,raw,name,*args,**kwargs):
        method=getattr(raw,name);result=method(*args,**kwargs)
        if result.status==9:
            dims={key.replace('used_','n_',1):int(value)
                  for key,value in result.outputs.items() if key.startswith('used_')}
            self.assertTrue(dims,(name,result.outputs))
            result=method(*args,**kwargs,**dims)
        self.assertEqual(result.status,0,(name,result.status))
        return result.outputs

    def test_hulls_all_components_and_native_geometry(self):
        raw=self.raw['spatial_hull'];called=set()
        for points in (np.array([[0.,0.],[2.,0.],[2.,1.],[0.,1.],[1.,.5]]),
                       np.array([[i,j,k] for i in (0.,1.) for j in (0.,1.) for k in (0.,1.)])):
            h=self.handle('hull');self.assertFalse(self.read(raw,'valid',h));called.add('valid')
            self.result(raw,'from_points',points,destination=h);called.add('from_points')
            reference=ConvexHull(points)
            values={name[4:]:self.read(raw,name,h) for name in raw._specs if name.startswith('get_')}
            called.update('get_'+name for name in values)
            np.testing.assert_array_equal(values['points'],points)
            self.assertEqual(values['status'],0)
            self.assertAlmostEqual(values['area'],reference.area,places=12)
            self.assertAlmostEqual(values['volume'],reference.volume,places=12)
            self.assertEqual(set(values['vertices']-1),set(reference.vertices))
            triangles=values['simplices']-1
            self.assertEqual(triangles.shape[0],points.shape[1])
            planes=values['equations']
            np.testing.assert_allclose(np.linalg.norm(planes[:-1,:],axis=0),1.,atol=2e-14)
            self.assertTrue(np.all(points@planes[:-1,:]+planes[-1,:]<=3e-13))
            for i in range(triangles.shape[1]):
                np.testing.assert_allclose(points[triangles[:,i]]@planes[:-1,i]+planes[-1,i],0.,atol=3e-13)
            self.assertTrue(np.all(values['neighbors']>=1))
            copied=values['points'];copied[:]=np.nan
            np.testing.assert_array_equal(self.read(raw,'get_points',h),points)
        self.assertEqual(called,set(raw._specs))

    def test_halfspace_all_components_and_bounded_intersections(self):
        raw=self.raw['spatial_halfspace'];called=set()
        for dimension in (2,3):
            inequalities=np.column_stack((np.vstack((np.eye(dimension),-np.eye(dimension))),
                                           -np.ones(2*dimension)))
            inside=np.zeros(dimension);h=self.handle('halfspace')
            self.assertFalse(self.read(raw,'valid',h));called.add('valid')
            self.result(raw,'from_halfspaces',inequalities,inside,destination=h);called.add('from_halfspaces')
            values={name[4:]:self.read(raw,name,h) for name in raw._specs if name.startswith('get_')}
            called.update('get_'+name for name in values)
            want=HalfspaceIntersection(inequalities,inside)
            rows=lambda x:sorted(map(tuple,np.round(x,12)))
            self.assertEqual(rows(values['intersections']),rows(want.intersections))
            np.testing.assert_array_equal(values['halfspaces'],inequalities)
            np.testing.assert_array_equal(values['interior_point'],inside)
            np.testing.assert_allclose(values['dual_points'],want.dual_points,atol=3e-14)
            self.assertEqual(set(values['dual_vertices']-1),set(want.dual_vertices))
            self.assertAlmostEqual(values['dual_volume'],want.dual_volume,places=12)
            self.assertAlmostEqual(values['dual_area'],want.dual_area,places=12)
            self.assertEqual(values['status'],0)
            self.assertEqual(values['dual_facets'].shape[0],dimension)
            self.assertEqual(values['dual_equations'].shape[0],dimension+1)
        self.assertEqual(called,set(raw._specs))

    def test_voronoi_all_components_methods_and_optional_inputs(self):
        raw=self.raw['spatial_voronoi'];called=set()
        for dimension in (2,3):
            points=np.vstack((np.eye(dimension),-np.eye(dimension)))
            h=self.handle('voronoi');self.assertFalse(self.read(raw,'valid',h));called.add('valid')
            self.result(raw,'from_points',points,destination=h);called.add('from_points')
            reference=SphericalVoronoi(points)
            if dimension==3:
                reference.sort_vertices_of_regions()
            values={name[4:]:self.read(raw,name,h) for name in raw._specs if name.startswith('get_')}
            called.update('get_'+name for name in values)
            np.testing.assert_array_equal(values['points'],points)
            self.assertEqual(values['radius'],1.);self.assertEqual(values['status'],0)
            rows=lambda x:sorted(map(tuple,np.round(x,12)))
            self.assertEqual(rows(values['vertices']),rows(reference.vertices))
            np.testing.assert_array_equal(values['center'],np.zeros(dimension))
            self.assertEqual(values['simplices'].shape[0],dimension)
            self.assertEqual(values['region_offsets'][0],1)
            self.assertEqual(values['region_offsets'][-1],len(values['region_vertices'])+1)
            for generator in range(1,len(points)+1):
                indices=self.read(raw,'region',h,generator)
                self.assertTrue(np.all((indices>=1)&(indices<=len(values['vertices']))))
                start,end=values['region_offsets'][generator-1:generator+1]-1
                np.testing.assert_array_equal(indices,values['region_vertices'][start:end])
            called.add('region')
            np.testing.assert_allclose(self.read(raw,'calculate_areas',h),reference.calculate_areas(),atol=5e-14)
            np.testing.assert_allclose(self.read(raw,'region_measures',h),
                                       np.full(len(points),(2*np.pi if dimension==2 else 4*np.pi)/len(points)),atol=6e-14)
            called.update(('calculate_areas','region_measures'))
            self.result(raw,'from_points',3.*points+2.,radius=3.,center=np.full(dimension,2.),
                        threshold=1e-7,destination=h)
            np.testing.assert_allclose(self.read(raw,'get_points',h),3.*points+2.)
        self.assertEqual(called,set(raw._specs))

    def test_ownership_failures_capacity_and_destination_rollback(self):
        points=np.array([[0.,0.],[1.,0.],[0.,1.]])
        h=self.handle('hull');raw=self.raw['spatial_hull']
        self.result(raw,'from_points',points,destination=h)
        for invalid in (np.ones((3,2)),points*np.nan,np.empty((0,2)),np.ones((4,4))):
            self.assertEqual(raw.from_points(invalid,destination=h).status,1)
            np.testing.assert_array_equal(self.read(raw,'get_points',h),points)
        self.assertEqual(raw.get_points(h,n_values1=2,n_values2=2).status,9)
        wrong=self.handle('halfspace')
        with self.assertRaises(ValueError):raw.get_points(wrong)
        h.close()
        with self.assertRaises(ValueError):raw.get_points(h)
        for label in ('hull','halfspace','voronoi','kdtree'):
            other=self.handle(label);other.close();other.close()

    def test_independent_concurrent_owners(self):
        raw=self.raw['spatial_hull']
        def work(i):
            h=self.owner.hull_create().outputs['handle']
            with closing(h):
                self.result(raw,'from_points',np.array([[0.,0.],[1.,0.],[0.,1.]])*(i+1),destination=h)
                return self.read(raw,'get_area',h),self.read(raw,'get_volume',h)
        expected=[work(i) for i in range(8)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            self.assertEqual(list(pool.map(work,range(8))),expected)

    def test_all_kdtree_query_and_count_methods(self):
        raw=self.raw['spatial_kdtree'];called=set()
        points=np.array([[0.,0.],[1.,0.],[0.,1.],[1.,1.],[.25,.25]])
        query=np.array([.1,.2]);tree=self.handle('kdtree');other=self.handle('kdtree')
        self.assertFalse(self.read(raw,'valid',tree));called.add('valid')
        self.result(raw,'from_points',points,destination=tree);called.add('from_points')
        self.result(raw,'from_points_scalar_box',points.copy(),0.,destination=other)
        called.add('from_points_scalar_box')
        self.assertEqual(self.read(raw,'get_size',tree),len(points));called.add('get_size')
        self.assertEqual(self.read(raw,'get_dimensions',tree),2);called.add('get_dimensions')
        for p in (None,1.,2.,1.5,np.inf):
            exponent=2. if p is None else p
            distance=np.linalg.norm(points-query,ord=exponent,axis=1)
            matrix=np.linalg.norm(points[:,None,:]-points[None,:,:],ord=exponent,axis=2)
            expected=np.lexsort((np.arange(len(points)),distance))[:3]
            for name in ('query','query_indices','query_squared','query_distances'):
                got=self.bounded(raw,name,tree,query,k=3,p=p)
                np.testing.assert_array_equal(got['indices'],expected+1)
                self.assertGreater(got['visited'],0)
                if 'distance' in got:np.testing.assert_allclose(got['distance'],distance[expected],rtol=3e-14)
                if 'distance2' in got:np.testing.assert_allclose(got['distance2'],distance[expected]**2,rtol=3e-14)
                called.add(name)
            got=self.result(raw,'nearest',tree,query,p=p)
            self.assertEqual(got['values'],expected[0]+1);called.add('nearest')
            radius=.76
            got=self.bounded(raw,'query_ball_point',tree,query,radius,p=p)
            np.testing.assert_array_equal(got['indices'],np.flatnonzero(distance<=radius)+1)
            called.add('query_ball_point')
            got=self.bounded(raw,'query_pairs',tree,radius,p=p)
            pairs=np.array([(i+1,j+1) for i in range(len(points)) for j in range(i+1,len(points))
                            if matrix[i,j]<=radius],dtype=np.intc).reshape(-1,2)
            np.testing.assert_array_equal(got['pairs'],pairs);called.add('query_pairs')
            got=self.bounded(raw,'query_ball_tree',tree,other,radius,p=p)
            rows=[np.flatnonzero(row<=radius)+1 for row in matrix]
            np.testing.assert_array_equal(got['row_ptr'],np.r_[1,1+np.cumsum(list(map(len,rows)))])
            np.testing.assert_array_equal(got['indices'],np.concatenate(rows))
            called.add('query_ball_tree')
            got=self.bounded(raw,'sparse_distance_matrix',tree,other,radius,p=p)
            i,j=np.nonzero(matrix<=radius)
            np.testing.assert_array_equal(got['row'],i+1)
            np.testing.assert_array_equal(got['column'],j+1)
            np.testing.assert_allclose(got['distance'],matrix[i,j],atol=3e-14)
            called.add('sparse_distance_matrix')
            got=self.result(raw,'count_neighbors_scalar',tree,other,radius,p=p)
            self.assertIsInstance(got['values'],int)
            self.assertEqual(got['values'],np.count_nonzero(matrix<=radius))
            called.add('count_neighbors_scalar')
            radii=np.array([radius,0.,2.])
            want=np.array([np.count_nonzero(matrix<=r) for r in radii],dtype=np.int64)
            got=self.bounded(raw,'count_neighbors_radii',tree,other,radii,p=p)
            self.assertEqual(got['values'].dtype,np.dtype(np.int64))
            np.testing.assert_array_equal(got['values'],want);called.add('count_neighbors_radii')
            weights=np.arange(1.,len(points)+1)
            weights_other=weights[::-1].copy()
            products=weights[:,None]*weights_other[None,:]
            got=self.result(raw,'weighted_count_neighbors_scalar',tree,other,radius,
                            weights_self=weights,weights_other=weights_other,p=p)
            self.assertAlmostEqual(got['values'],products[matrix<=radius].sum(),places=12)
            called.add('weighted_count_neighbors_scalar')
            got=self.bounded(raw,'weighted_count_neighbors_radii',tree,other,radii,
                             weights_self=weights,weights_other=weights_other,p=p)
            np.testing.assert_allclose(got['values'],[products[matrix<=r].sum() for r in radii],atol=3e-13)
            called.add('weighted_count_neighbors_radii')
        self.assertEqual(called,set(raw._specs))

    def test_kdtree_periodicity_histograms_empty_results_and_int64_counts(self):
        raw=self.raw['spatial_kdtree'];tree=self.handle('kdtree');other=self.handle('kdtree')
        points=np.array([[.05,.1],[.95,.9],[.3,.4]])
        self.result(raw,'from_points',points,boxsize=np.ones(2),destination=tree)
        self.result(raw,'from_points_scalar_box',points.copy(),boxsize=1.,destination=other)
        x=np.array([1.01,-.05]);gap=np.abs(points-x);gap=np.mod(gap,1.);gap=np.minimum(gap,1.-gap)
        distance=np.linalg.norm(gap,axis=1);order=np.argsort(distance)
        got=self.bounded(raw,'query',tree,x,k=3)
        np.testing.assert_array_equal(got['indices'],order+1)
        np.testing.assert_allclose(got['distance'],distance[order],atol=3e-14)
        radii=np.array([0.,.2,.6])
        delta=np.abs(points[:,None,:]-points[None,:,:]);delta=np.minimum(delta,1.-delta)
        pairwise=np.linalg.norm(delta,axis=2)
        cumulative=np.array([np.count_nonzero(pairwise<=r) for r in radii],dtype=np.int64)
        got=self.bounded(raw,'count_neighbors_radii',tree,other,radii,cumulative=False)
        np.testing.assert_array_equal(got['values'],np.diff(np.r_[0,cumulative]))
        got=self.bounded(raw,'count_neighbors_radii',tree,other,[])
        self.assertEqual(got['values'].shape,(0,))
        self.assertEqual(got['values'].dtype,np.dtype(np.int64))
        self.assertEqual(raw.count_neighbors_radii(tree,other,[1.,0.],cumulative=False).status,1)
        self.assertEqual(raw.query(tree,x,k=4).status,1)
        self.assertEqual(raw.weighted_count_neighbors_scalar(tree,other,1.,weights_self=[1.]).status,1)
        self.assertEqual(raw.count_neighbors_scalar(tree,tree,0.).status,9)
        for invalid in (np.ones((0,2)),[[np.nan,0.]],np.ones((3,0))):
            self.assertEqual(raw.from_points(invalid,destination=tree).status,1)
            self.assertEqual(self.read(raw,'get_size',tree),3)
        # Whole-subtree counting produces a valid result beyond the C-int range.
        count=50000
        self.result(raw,'from_points',np.zeros((count,1)),destination=tree)
        self.result(raw,'from_points',np.zeros((count,1)),destination=other)
        self.assertEqual(self.result(raw,'count_neighbors_scalar',tree,other,0.)['values'],count**2)
        got=self.bounded(raw,'count_neighbors_radii',tree,other,[0.])
        np.testing.assert_array_equal(got['values'],np.array([count**2],dtype=np.int64))

    def test_owned_python_factories_properties_and_contexts(self):
        points=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.]])
        with self.spatial.ConvexHull(points) as hull:
            self.assertTrue(hull.valid)
            self.assertAlmostEqual(hull.volume,1.)
            self.assertEqual(hull.simplices.shape,(4,2))
            self.assertTrue(np.all(hull.vertices>=0))
            self.assertEqual(hull.equations.shape,(4,3))
            for operation in (copy.copy,copy.deepcopy,pickle.dumps):
                with self.assertRaises(TypeError):operation(hull)
            points[:]=17.
            self.assertLess(hull.points.max(),2.)
        self.assertTrue(hull.closed)
        self.assertFalse(hull.valid)
        with self.assertRaises(ValueError):_ = hull.volume
        constraints=np.array([[1.,0.,-1.],[-1.,0.,-1.],[0.,1.,-1.],[0.,-1.,-1.]])
        with self.spatial.HalfspaceIntersection(constraints,[0.,0.]) as poly:
            self.assertEqual(poly.intersections.shape,(4,2))
            self.assertTrue(np.all(poly.dual_facets>=0))
            self.assertEqual(poly.dual_equations.shape[1],3)
        angles=np.array([0.,.4,2.,4.])
        sites=np.column_stack((np.cos(angles),np.sin(angles)))
        with self.spatial.SphericalVoronoi(sites) as diagram:
            measures=diagram.calculate_areas()
            np.testing.assert_allclose(np.sort(measures),
                np.sort(SphericalVoronoi(sites).calculate_areas()),atol=3e-14)
            edges=diagram.simplices
            np.testing.assert_allclose(measures,np.mod(angles[edges[:,1]]-angles[edges[:,0]],2*np.pi),atol=3e-14)
            arc=np.diff(np.r_[angles,2*np.pi])
            np.testing.assert_allclose(diagram.region_measures(),.5*(arc+np.roll(arc,1)),atol=3e-14)
            self.assertAlmostEqual(diagram.region_measures().sum(),2*np.pi,places=13)
            for i,region in enumerate(diagram.regions):
                np.testing.assert_array_equal(diagram.region(i),region)
            self.assertTrue(np.all(diagram.region_vertices>=0))
            self.assertEqual(diagram.region_offsets[0],0)
            with self.assertRaises(IndexError):diagram.region(len(sites))

    def test_owned_python_kdtree_self_queries_weights_and_storage(self):
        points=np.array([[0.,0.],[1.,0.],[0.,1.],[.2,.2]])
        with self.spatial.KDTree(points) as tree:
            self.assertEqual((tree.n,tree.m),(4,2))
            self.assertTrue(tree.valid)
            self.assertEqual(tree.nearest([0.,0.]),0)
            distance,index=tree.query([0.,0.])
            self.assertEqual((distance,index),(0.,0))
            distances,indices,visited=tree.query([0.,0.],k=2,return_visited=True)
            np.testing.assert_array_equal(indices,[0,3]);self.assertGreater(visited,0)
            np.testing.assert_allclose(distances,[0.,np.sqrt(.08)],atol=2e-14)
            self.assertEqual(tree.count_neighbors(tree,0.),4)
            counts=tree.count_neighbors(tree,[0.,.5])
            self.assertEqual(counts.dtype,np.dtype(np.int64))
            np.testing.assert_array_equal(counts,[4,6])
            weights=np.arange(1.,5.)
            self.assertEqual(tree.count_neighbors(tree,0.,weights=weights),np.dot(weights,weights))
            np.testing.assert_array_equal(tree.query_ball_point([0.,0.],.5),[0,3])
            self.assertEqual(tree.query_pairs(.5),{(0,3)})
            np.testing.assert_array_equal(tree.query_pairs(.5,output_type='ndarray'),[[0,3]])
            rows=tree.query_ball_tree(tree,.5)
            self.assertEqual(rows,[[0,3],[1],[2],[0,3]])
            offsets,indices=tree.query_ball_tree(tree,.5,return_csr=True)
            np.testing.assert_array_equal(offsets,[0,2,3,4,6])
            np.testing.assert_array_equal(indices,[0,3,1,2,0,3])
            matrix=tree.sparse_distance_matrix(tree,0.)
            self.assertEqual(matrix,{(i,i):0. for i in range(4)})
            row,column,values=tree.sparse_distance_matrix(tree,0.,output_type='coo')
            np.testing.assert_array_equal(row,np.arange(4))
            np.testing.assert_array_equal(column,np.arange(4))
            np.testing.assert_array_equal(values,0.)
            snapshot=tree.data;points[:]=np.nan;snapshot[:]=np.inf
            self.assertTrue(np.all(np.isfinite(tree.data)))
            with tree.clone() as other:
                self.assertEqual(tree.count_neighbors(other,0.),4)
            with self.assertRaises(ValueError):tree.query([0.,0.],k=5)
            with self.assertRaises(ValueError):tree.query_pairs(1.,output_type='bad')
        with self.assertRaises(ValueError):tree.clone()
        with self.assertRaises(ValueError):_ = tree.data
        with self.assertRaises(ValueError):_ = tree.boxsize
        with self.spatial.KDTree([[.05],[.95]],boxsize=1.) as periodic:
            self.assertEqual(periodic.nearest([1.01]),0)
        with self.spatial.KDTree([[.05],[.95]],boxsize=[1.]) as periodic:
            self.assertEqual(periodic.nearest([1.01]),0)

    def test_strict_c_cpp_clients(self):
        headers=''.join((fixture.ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in GROUPS)
        def call(group,name,**changes):
            symbol='scifort_'+group+'_'+name
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1])
            args=dict(handle='&hull',status='&status',destination='hull',self='hull',
                n_points1='3',n_points2='2',points='points',n_values1='8',n_values2='2',
                values='buffer',used_values1='&used1',used_values2='&used2',
                n_boxsize1='0',has_boxsize='0',boxsize='box',other='other',radius='0',
                has_p='0',p='0',visited='&visited',n_radii1='2',radii='radii',
                has_cumulative='0',cumulative='0',has_radius='0',has_center='0',n_center1='0',center='box',
                has_threshold='0',threshold='0',n_halfspaces1='4',n_halfspaces2='3',halfspaces='constraints',
                n_interior_point1='2',interior_point='box',generator='1')
            args.update(changes)
            return symbol+'('+','.join(args[p] for p in params)+');'
        lines=['#include <stdint.h>','#include <math.h>']+[
            '#include "scifort_generated_'+g+'.h"' for g in GROUPS]
        lines+=['int main(void){','void *hull=0,*tree=0,*other=0,*voronoi=0,*poly=0;',
            'int status,used1,used2,visited,ids[8];int64_t count,counts[2];',
            'double points[6]={0,1,0,0,0,1},buffer[16],volume,radius,box[2]={0,0},radii[2]={0,1};',
            'double circle[8]={1,0,-1,0,0,1,0,-1};',
            'double constraints[12]={1,-1,0,0,0,0,1,-1,-1,-1,-1,-1};',
            call('spatial','hull_create'),call('spatial','kdtree_create',handle='&tree'),
            call('spatial','kdtree_create',handle='&other'),call('spatial','voronoi_create',handle='&voronoi'),
            call('spatial','halfspace_create',handle='&poly'),
            call('spatial_hull','from_points'),'if(status)return 1;',
            call('spatial_hull','get_volume',values='&volume'),'if(status||fabs(volume-.5)>1e-14)return 2;',
            call('spatial_hull','from_points',n_points1='2'),'if(status!=1)return 3;',
            call('spatial_hull','get_volume',values='&volume'),'if(status||fabs(volume-.5)>1e-14)return 4;',
            call('spatial_hull','get_points',n_values1='0',n_values2='0'),
            'if(status!=9||used1!=3||used2!=2)return 5;',
            call('spatial_kdtree','from_points',destination='tree'),
            call('spatial_kdtree','from_points',destination='other'),
            call('spatial_kdtree','count_neighbors_scalar',self='tree',values='&count'),
            'if(status||count!=3||visited<0)return 6;',
            call('spatial_kdtree','count_neighbors_radii',self='tree',values='counts',n_values1='2'),
            'if(status||used1!=2||counts[0]!=3||counts[1]!=7)return 7;',
            call('spatial_kdtree','count_neighbors_scalar',self='tree',other='tree',values='&count'),
            'if(status!=9||count!=3)return 8;',
            call('spatial_halfspace','from_halfspaces',destination='poly'),'if(status)return 9;',
            call('spatial_halfspace','get_intersections',self='poly',n_values1='4'),
            'if(status||used1!=4||used2!=2)return 10;',
            'for(int i=0;i<8;i++){if(fabs(fabs(buffer[i])-1)>1e-13)return 11;}',
            call('spatial_voronoi','from_points',points='circle',n_points1='4',destination='voronoi'),
            'if(status)return 12;',
            call('spatial_voronoi','get_radius',self='voronoi',values='&radius'),
            'if(status||radius!=1)return 13;',
            call('spatial_voronoi','region',self='voronoi',values='ids'),
            'if(status||used1!=2||ids[0]<1||ids[1]<1)return 14;',
            call('spatial','hull_destroy'),call('spatial','kdtree_destroy',handle='&tree'),
            call('spatial','kdtree_destroy',handle='&other'),call('spatial','voronoi_destroy',handle='&voronoi'),
            call('spatial','halfspace_destroy',handle='&poly'),'return status;}']
        client=self.folder/'owned_geometry_client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            executable=self.folder/(compiler+'-owned-geometry-client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',fixture.ROOT/'include',client,self.path,'-o',executable],cwd=self.folder)
            fixture.run([executable],cwd=self.folder,env=self.environment)

    def test_documented_example_and_concurrent_conveniences(self):
        guide=(fixture.ROOT/'docs/spatial_objects_c_api.md').read_text(encoding='utf-8')
        example=re.search(r'```python\n(.*?)```',guide,re.S)[1]
        with redirect_stdout(io.StringIO()) as printed:
            exec(compile(example,'spatial_objects_c_api.md','exec'),{'api':SimpleNamespace(spatial=self.spatial)})
        self.assertTrue(printed.getvalue())
        def work(i):
            with self.spatial.KDTree([[0.,0.],[1.,0.],[0.,1.]]) as tree:
                result=tree.query([.1*i,.2],k=2)
                count=tree.count_neighbors(tree,1.)
            with self.spatial.ConvexHull([[0.,0.],[1.,0.],[0.,1.]]) as hull:
                return result,count,hull.volume
        expected=[work(i) for i in range(8)]
        with ThreadPoolExecutor(max_workers=4) as pool:
            actual=list(pool.map(work,range(8)))
        for first,second in zip(actual,expected):
            np.testing.assert_array_equal(first[0][0],second[0][0])
            np.testing.assert_array_equal(first[0][1],second[0][1])
            self.assertEqual(first[1:],second[1:])
