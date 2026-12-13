# SPDX-License-Identifier: MIT
"""Generated image measurement, morphology, distance and watershed interfaces."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage
from build_library import ROOT
from scifort import _generated
from scifort.ndimage import NDImage
import test_quadrature_c_api as fixture

GROUPS=('ndimage_chamfer','ndimage_distance','ndimage_measurements','ndimage_morphology','ndimage_watershed')


class RecordingGroup:
    def __init__(self,group,name,called):self.group,self.name,self.called=group,name,called

    def __getattr__(self,name):
        method=getattr(self.group,name)
        def invoke(*args,**kwargs):
            result=method(*args,**kwargs)
            if result.status==0:self.called.add((self.name,name))
            return result
        return invoke


class NDImageTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label='ndimage-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.called=set()
        cls.groups={g:RecordingGroup(getattr(_generated,g[0].upper()+g[1:])(cls.library),g,cls.called) for g in GROUPS}
        cls.api=NDImage(cls.groups)

    def assert_values(self,actual,expected):
        np.testing.assert_allclose(actual,expected,rtol=3e-12,atol=3e-12,equal_nan=True)

    def test_initial_morphology(self):
        x=np.zeros((4,5),bool);x[1,2]=True
        result=self.groups['ndimage_morphology'].binary_dilation(
            x=x.ravel(order='F').astype(np.intc),x_shape=np.array(x.shape,np.intc),
            y_shape=np.array(x.shape,np.intc),structure_shape=np.empty(0,np.intc),
            mask_shape=np.empty(0,np.intc),n_y=x.size)
        self.assertEqual(result.status,0)
        np.testing.assert_array_equal(result.outputs['y'].reshape(x.shape,order='F'),ndimage.binary_dilation(x))

    def test_initial_measurements(self):
        labels=np.array([[1,0,2],[2,1,2]],np.intc)
        result=self.groups['ndimage_measurements'].count_labels(labels=labels.ravel(order='F'),
            labels_shape=np.array(labels.shape,np.intc),index=np.array([0,1,2,9],np.intc),n_counts1=4)
        self.assertEqual(result.status,0)
        np.testing.assert_array_equal(result.outputs['counts'],[1,2,3,0])

    def test_initial_distance_features(self):
        x=np.ones((4,5),bool);x[1,2]=False
        result=self.groups['ndimage_distance'].distance_transform_edt(
            x=x.ravel(order='F').astype(np.intc),x_shape=np.array(x.shape,np.intc),
            y_shape=np.array(x.shape,np.intc),n_y=x.size,want_feature_indices=1,
            n_feature_indices1=2,n_feature_indices2=x.size)
        self.assertEqual(result.status,0)
        distance,sites=ndimage.distance_transform_edt(x,return_indices=True)
        np.testing.assert_allclose(result.outputs['y'].reshape(x.shape,order='F'),distance)
        np.testing.assert_array_equal(result.outputs['feature_indices'].reshape((2,*x.shape),order='F')-1,sites)

    def test_measurements_scipy_labels_defaults_views_and_missing(self):
        x=(np.arange(20.).reshape(4,5)+1)/3
        labels=np.array([[0,2,2,-3,5],[5,2,0,-3,5],[0,0,2,5,-3],[-3,2,5,0,0]],np.intc)
        ids=np.array([2,-3,0,2,99],np.intc)
        for a,b in ((x,labels),(x[::-1,::2],labels[::-1,::2]),(x.astype('>f8'),labels.astype('>i4'))):
            for name in ('sum_labels','mean','variance','standard_deviation','minimum','maximum','center_of_mass'):
                with self.subTest(name=name):
                    function=getattr(self.api,name);reference=getattr(ndimage,name)
                    self.assert_values(function(a,b,ids),reference(a,b,ids))
                    self.assert_values(function(a,b,2),reference(a,b,2))
                    self.assert_values(function(a,b),reference(a,b))
                    self.assert_values(function(a),reference(a))
            self.assert_values(self.api.count_labels(b,ids),[(b==i).sum() for i in ids])
            self.assertEqual(self.api.mean(a,b,[]).size,0)
        for name in ('minimum_position','maximum_position'):
            function=getattr(self.api,name);reference=getattr(ndimage,name)
            self.assertEqual(function(x,labels,ids[:-1]),reference(x,labels,ids[:-1]))
            self.assertEqual(function(x,labels,99),(-1,-1))
        actual=self.api.extrema(x,labels,ids[:-1]);expected=ndimage.extrema(x,labels,ids[:-1])
        for a,b in zip(actual,expected):self.assert_values(a,b)
        for actual,expected in zip(self.api.histogram(x,0.,7.,5,labels,ids),
                                   ndimage.histogram(x,0.,7.,5,labels,ids)):
            if expected is None:self.assertIsNone(actual)
            else:np.testing.assert_array_equal(actual,expected)
        np.testing.assert_array_equal(self.api.histogram(x,0.,7.,5),ndimage.histogram(x,0.,7.,5))
        tie=np.ones((3,4));regions=np.zeros((3,4),np.intc);regions[0,3]=2;regions[1,0]=2
        self.assertEqual(self.api.minimum_position(tie,regions,2),(0,3))

    def test_boxes_value_indices_and_reduction_callbacks(self):
        labels=np.array([[0,2,2,-3],[5,2,0,-3],[0,0,5,-3]],np.intc)
        x=np.arange(labels.size,dtype=float).reshape(labels.shape)
        self.assertEqual(self.api.find_objects(labels),ndimage.find_objects(labels))
        selected=self.api.bounding_boxes(labels,[2,-3,0,99])
        for label,box in zip((2,-3,0,99),selected):
            coords=np.where(labels==label)
            expected=None if not coords[0].size else tuple(slice(int(c.min()),int(c.max())+1) for c in coords)
            self.assertEqual(box,expected)
        for ignore in (None,0):
            actual=self.api.value_indices(labels,ignore);expected=ndimage.value_indices(labels,ignore_value=ignore)
            self.assertEqual(set(actual),set(expected))
            for key in actual:
                for a,b in zip(actual[key],expected[key]):np.testing.assert_array_equal(a,b)
        ids=np.array([2,-3,2,99],np.intc)
        def weighted(values):
            self.assertFalse(values.flags.writeable)
            return np.dot(np.arange(1,values.size+1),values)
        expected=[np.dot(np.arange(1,np.count_nonzero(labels==i)+1),x[labels==i])
                  if np.any(labels==i) else -17. for i in ids]
        self.assert_values(self.api.labeled_comprehension(x,labels,ids,weighted,-17.),expected)
        self.assert_values(self.api.labeled_comprehension(x,labels,ids,np.sum,-17.),
            ndimage.labeled_comprehension(x,labels,ids,np.sum,float,-17.))
        self.assert_values(self.api.labeled_comprehension(x,labels,ids,
            lambda v:self.api.mean(v),-17.),[x[labels==i].mean() if np.any(labels==i) else -17. for i in ids])
        marker=RuntimeError('original region callback')
        def failed(v):raise marker
        with self.assertRaises(RuntimeError) as caught:self.api.labeled_comprehension(x,labels,ids,failed)
        self.assertIs(caught.exception,marker)
        raw=self.groups['ndimage_measurements']
        result=raw.value_indices(x=labels.ravel(order='F'),x_shape=np.array(labels.shape,np.intc),
            n_values1=0,n_starts1=0,n_coordinates1=2,n_coordinates2=0)
        self.assertEqual(result.status,9)
        self.assertEqual(result.outputs['values_used1'],4)
        self.assertEqual(result.outputs['coordinates_used2'],labels.size)

    def test_binary_morphology_footprints_masks_origins_and_labels(self):
        rng=np.random.default_rng(2026);x=rng.random((7,8))>.55
        structure=np.array([[0,1,1],[1,1,0]],bool);mask=rng.random(x.shape)>.25
        for name in ('binary_dilation','binary_erosion','binary_opening','binary_closing'):
            for options in ({},{'structure':structure,'origin':[-1,0],'mask':mask,'border_value':1},
                            {'iterations':2},{'iterations':0}):
                with self.subTest(name=name,options=tuple(options)):
                    np.testing.assert_array_equal(getattr(self.api,name)(x,**options),
                                                  getattr(ndimage,name)(x,**options))
        hole=np.ones((7,8),bool);hole[2:5,2:6]=False
        np.testing.assert_array_equal(self.api.binary_fill_holes(hole),ndimage.binary_fill_holes(hole))
        seed=np.zeros(x.shape,bool);seed[2,3]=True
        np.testing.assert_array_equal(self.api.binary_propagation(seed,mask=x),ndimage.binary_propagation(seed,mask=x))
        hit=np.array([[1,0,0],[0,1,0],[0,0,0]],bool)
        np.testing.assert_array_equal(self.api.binary_hit_or_miss(x,hit),ndimage.binary_hit_or_miss(x,hit))
        for dtype in (bool,np.int32,float):
            actual,count=self.api.label(x.astype(dtype));expected,n=ndimage.label(x)
            self.assertEqual(count,n);np.testing.assert_array_equal(actual,expected)
        for rank in (1,2,3):
            for connectivity in (0,1,rank):
                np.testing.assert_array_equal(self.api.generate_binary_structure(rank,connectivity),
                                              ndimage.generate_binary_structure(rank,connectivity))
        footprint=ndimage.generate_binary_structure(2,1)
        for iterations in (0,1,2,3):
            np.testing.assert_array_equal(self.api.iterate_structure(footprint,iterations),
                                          ndimage.iterate_structure(footprint,iterations))
        actual,origin=self.api.iterate_structure(footprint,3,[1,-1])
        expected,wanted=ndimage.iterate_structure(footprint,3,[1,-1])
        np.testing.assert_array_equal(actual,expected);np.testing.assert_array_equal(origin,wanted)

    def test_selected_axes_and_high_rank_morphology(self):
        rng=np.random.default_rng(814);x=rng.random((4,3,5))>.6
        structure=np.array([True,True,False]);expected=np.empty_like(x)
        for i in range(x.shape[0]):
            for j in range(x.shape[2]):expected[i,:,j]=ndimage.binary_dilation(x[i,:,j],structure)
        np.testing.assert_array_equal(self.api.binary_dilation(x,structure,axes=[1]),expected)
        for rank in (1,4,8,15):
            shape=(3,)+(1,)*(rank-1);x=np.zeros(shape,bool);x[(1,)+(0,)*(rank-1)]=True
            np.testing.assert_array_equal(self.api.binary_dilation(x,axes=[0]).ravel(),[True,True,True])
            actual,count=self.api.label(x,axes=[0]);self.assertEqual(count,1)
            np.testing.assert_array_equal(actual,x.astype(np.intc))
        np.testing.assert_array_equal(self.api.binary_dilation(np.array([False,True]),axes=[]),[False,True])

    def test_distance_metrics_features_and_sampling(self):
        x=np.ones((4,5),bool);x[0,1]=False;x[3,4]=False
        for sampling in (None,[.7,1.4]):
            distance,sites=self.api.distance_transform_edt(x,sampling,return_indices=True)
            self.assert_values(distance,ndimage.distance_transform_edt(x,sampling))
            self.assertFalse(np.any(x[tuple(sites)]))
            spacing=np.ones(2) if sampling is None else np.array(sampling)
            self.assert_values(distance,np.sqrt(np.sum(((np.indices(x.shape)-sites)*spacing[:,None,None])**2,axis=0)))
        for metric in ('euclidean','taxicab','chessboard'):
            self.assert_values(self.api.distance_transform_bf(x,metric),ndimage.distance_transform_bf(x,metric))
        for metric in ('taxicab','chessboard'):
            np.testing.assert_array_equal(self.api.distance_transform_cdt(x,metric),ndimage.distance_transform_cdt(x,metric))
        sites=np.argwhere(~x);coords=np.indices(x.shape)
        expected=np.minimum.reduce([2*abs(coords[0]-p[0])+3*abs(coords[1]-p[1]) for p in sites])
        self.assert_values(self.api.distance_transform_cdt(x,'taxicab',axis_weights=[2,3]),expected)
        self.assert_values(self.api.distance_transform_edt(np.ones((2,3))),ndimage.distance_transform_edt(np.ones((2,3))))
        indices=self.api.distance_transform_edt(x,return_distances=False,return_indices=True)
        self.assertEqual(indices.shape,(2,*x.shape))

    def test_weighted_distance_and_watershed(self):
        x=np.ones((3,4),bool);x[0,1]=False;x[2,3]=False
        weights=np.array([[0,2,0],[5,0,1],[0,3,0]],np.intc)
        n=x.size;paths=np.full((n,n),np.inf);np.fill_diagonal(paths,0.)
        for p in np.ndindex(x.shape):
            a=np.ravel_multi_index(p,x.shape)
            for k in np.ndindex(weights.shape):
                q=tuple(p[d]+k[d]-1 for d in range(2))
                if weights[k]>0 and all(0<=q[d]<x.shape[d] for d in range(2)):
                    paths[a,np.ravel_multi_index(q,x.shape)]=weights[k]
        for k in range(n):paths=np.minimum(paths,paths[:,k,None]+paths[None,k,:])
        wanted=np.min(paths[:,np.flatnonzero(~x.ravel())],axis=1).reshape(x.shape)
        distance,sites=self.api.distance_transform_weighted_cdt(x,weights,return_indices=True)
        self.assert_values(distance,np.where(np.isfinite(wanted),wanted,-1))
        self.assertFalse(np.any(x[tuple(sites)]))
        image=np.array([[4,3,2,3],[3,1,2,4],[2,2,3,5]],np.uint16)
        markers=np.zeros(image.shape,np.intc);markers[0,0]=1;markers[-1,-1]=2
        np.testing.assert_array_equal(self.api.watershed_ift(image,markers,legacy_linear_bounds=True),
                                      ndimage.watershed_ift(image,markers))

    def test_errors_nonfinite_and_concurrent_calls(self):
        for operation in (lambda:self.api.mean([1,np.nan]),lambda:self.api.mean([1,2],[1]),
            lambda:self.api.binary_dilation([0,1],structure=[1,1,1],axes=[]),
            lambda:self.api.distance_transform_edt([0,1],sampling=0),
            lambda:self.api.distance_transform_edt([0,1],return_distances=False),
            lambda:self.api.watershed_ift([-1,2],[1,0])):
            with self.assertRaises(ValueError):operation()
        x=np.zeros((3,4),bool);x[1,2]=True
        def work(i):return self.api.binary_dilation(x),self.api.mean(np.arange(12.).reshape(3,4)+i)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for i,(mask,mean) in enumerate(pool.map(work,range(12))):
                np.testing.assert_array_equal(mask,ndimage.binary_dilation(x));self.assertAlmostEqual(mean,5.5+i)

    def test_native_regressions(self):
        names=('test_ndimage_morphology','test_ndimage_label_selected_axes',
               'test_ndimage_propagation_axes','test_ndimage_value_indices','test_ndimage_hit_or_miss')
        for name in names:
            with self.subTest(program=name):
                text=(ROOT/'test'/(name+'.f90')).read_text(encoding='ascii');lines=[];skip=False
                for line in text.splitlines():
                    if skip:skip=line.rstrip().endswith('&');continue
                    if re.match(r'\s*use scifort_ndimage\s*,',line,re.I):
                        skip=line.rstrip().endswith('&')
                        lines+=['    use scifort_ndimage_morphology','    use scifort_ndimage_measurements']
                        if 'ndimage_status_invalid_input' in text:
                            lines+=['    use scifort_ndimage_morphology, only: &',
                                '        ndimage_status_invalid_input => morphology_status_invalid_input']
                    else:lines.append(line)
                source=self.folder/(name+'.f90');source.write_text('\n'.join(lines)+'\n')
                exe=self.folder/(name+'.exe')
                fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_strict_c_cpp_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in GROUPS)
        def call(symbol,values):
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1])
            return symbol+'('+','.join(values[n] for n in params)+');'
        values=dict(n_x='3',n_y='3',n_structure='0',n_origin1='0',n_mask='0',n_axes1='0',
            rank_x='1',rank_y='1',rank_structure='0',rank_mask='0',x_shape='shape',y_shape='shape',
            structure_shape='dummy',mask_shape='dummy',x='x',y='y',status='&status')
        for name in ('structure','mask','origin','axes','connectivity','iterations','border_value'):
            values[name]='dummy' if name in ('structure','mask','origin','axes') else '0'
            values['has_'+name]='0'
        dilation=call('scifort_ndimage_morphology_binary_dilation',values)
        reduction=call('scifort_ndimage_measurements_labeled_comprehension',dict(n_x='6',n_labels='6',n_index1='3',
            n_values1='3',rank_x='2',rank_labels='2',x_shape='matrix_shape',labels_shape='matrix_shape',
            x='data',labels='labels',index='ids',func='reduce',func_context='&shift',default='-11.',
            values='reduced',status='&status'))
        edt=call('scifort_ndimage_distance_distance_transform_edt',dict(n_x='3',n_y='3',n_sampling1='0',
            n_feature_indices1='1',n_feature_indices2='3',rank_x='1',rank_y='1',x_shape='shape',y_shape='shape',
            x='foreground',y='distances',status='&status',has_sampling='0',sampling='unused',
            want_feature_indices='1',feature_indices='sites'))
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in GROUPS)
        text+='''
#include <math.h>
static double reduce(int n,const double *x,void *context){
 double value=*(const double *)context;for(int i=0;i<n;i++)value+=(i+1)*x[i];return value;
}
int main(void){
 int status=0,shape[1]={3},dummy[1]={0},x[3]={0,1,0},y[3]={-71,-71,-71};
 int matrix_shape[2]={2,3},labels[6]={1,1,2,2,2,0},ids[3]={1,2,9};
 int foreground[3]={1,0,1},sites[3]={0};
 double data[6]={1,2,3,4,5,6},reduced[3],shift=2.,distances[3],unused[1]={1.};
'''+dilation+'''
if(status || y[0]!=1 || y[1]!=1 || y[2]!=1)return 1;
x[0]=2;y[0]=y[1]=y[2]=-71;
'''+dilation+'''
if(status!=9 || y[0]!=-71 || y[1]!=-71 || y[2]!=-71)return 2;
'''+reduction+'''
if(status || reduced[0]!=7. || reduced[1]!=27. || reduced[2]!=-11.)return 3;
'''+edt+'''
if(status || distances[0]!=1. || distances[1]!=0. || distances[2]!=1.)return 4;
if(sites[0]!=2 || sites[1]!=2 || sites[2]!=2)return 5;
return 0;}
'''
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/(compiler+'_ndimage.c');source.write_text(text)
            exe=self.folder/(compiler+'_ndimage.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_zz_all_numerical_overloads_succeed(self):
        expected=set()
        for group in GROUPS:
            cfg=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            expected.update((group,e['name']) for e in cfg['entries'])
        self.assertEqual(len(expected),33)
        self.assertEqual(expected-self.called,set())


if __name__=='__main__':unittest.main()
