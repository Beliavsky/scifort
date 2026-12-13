# SPDX-License-Identifier: MIT
"""Every generated clustering overload, NumPy conventions and explicit RNG streams."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.cluster import hierarchy as h, vq
from scipy.spatial.distance import pdist, squareform
from build_library import ROOT
from scifort import _generated
from scifort.cluster import Clustering
from scifort.random import RandomState
import test_quadrature_c_api as fixture

GROUPS=('cluster_vq','cluster_hierarchy')


def partition(actual,expected):
    np.testing.assert_array_equal(actual[:,None]==actual[None,:],expected[:,None]==expected[None,:])


class ClusterTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+name+'_generated.f90' for name in GROUPS)
    build_label='cluster-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.cluster=Clustering(cls.groups)
        cls.vq=cls.cluster.vq;cls.h=cls.cluster.hierarchy
        cls.x=np.array([[0.,1.],[1.2,.1],[3.,2.],[6.3,1.3],[9.,3.7]])
        cls.y=pdist(cls.x);cls.z0=h.linkage(cls.y,method='average')
        cls.z=cls.z0.copy();cls.z[:,:2]+=1
        cls.r=h.inconsistent(cls.z0);cls.monocrit=h.maxdists(cls.z0)
        cls.labels=h.fcluster(cls.z0,3.,criterion='distance').astype(np.intc)

    @classmethod
    def stream(cls,seed=123):return RandomState(cls.groups['cluster_vq'],seed)

    def test_every_vq_overload_and_native_streams(self):
        native=self.folder/'cluster_native_reference.f90';native.write_text(NATIVE_STREAM_SOURCE,encoding='ascii')
        executable=self.folder/'cluster_native_reference.exe'
        fixture.run([self.compiler,*self.flags,'-I',self.folder,native,*self.objects,'-o',executable],cwd=self.folder)
        x=np.array([-2.,-1.,0.,4.,5.,6.]);matrix=np.column_stack([x,x]);called=set()
        raw=self.groups['cluster_vq']
        for name,spec in raw._specs.items():
            with self.subTest(name=name):
                vector='vector' in name;data=x if vector else matrix;initial=data[[0,-1]]
                options=dict(obs=data)
                for arg,meta in spec['metadata'].items():
                    if meta['intent']=='out' and meta['rank'] and arg!='values':
                        shape=(2,)+(data.shape[1:] if not vector else ()) if arg=='centroids' else (len(data),)
                        for j,n in enumerate(shape,1):options['n_'+arg+str(j)]=n
                count=name.endswith('_count')
                if count:
                    state=self.stream();options.update(state=state,k=2)
                    if name.startswith('kmeans2'):options['init']='++'
                    else:options['restarts']=3
                elif name.startswith('kmeans'):options['initial']=initial
                elif name.startswith('vq'):options['codebook']=initial
                result=getattr(raw,name)(**options);self.assertEqual(result.status,0)
                self.assertEqual(result.outputs.get('native_code',0),0)
                if name.startswith('whiten'):np.testing.assert_allclose(result.outputs['values'],vq.whiten(data))
                elif name.startswith('vq'):
                    labels,distances=vq.vq(data,initial)
                    np.testing.assert_array_equal(result.outputs['labels'],labels+1)
                    np.testing.assert_allclose(result.outputs['distances'],distances)
                elif count:
                    mode=(2 if vector else 1)+(0 if name.startswith('kmeans2') else 2)
                    tokens=fixture.run([executable,str(mode)],cwd=self.folder,env=self.environment).split()
                    code,nc,nf,nl=map(int,tokens[:4]);self.assertEqual(code,0)
                    centers=np.array(tokens[5:5+nc*nf],float).reshape((nc,nf),order='F')
                    np.testing.assert_allclose(result.outputs['centroids'],centers[:,0] if vector else centers)
                    offset=5+nc*nf
                    if nl:np.testing.assert_array_equal(result.outputs['labels'],np.array(tokens[offset:offset+nl],int))
                    else:np.testing.assert_allclose(result.outputs['distortion'],float(tokens[4]))
                    np.testing.assert_array_equal(state.state,np.array(tokens[offset+nl:],np.int64))
                elif name.startswith('kmeans2'):
                    centers,labels=vq.kmeans2(data,initial,minit='matrix')
                    np.testing.assert_allclose(result.outputs['centroids'],centers)
                    np.testing.assert_array_equal(result.outputs['labels'],labels+1)
                else:
                    centers,distortion=vq.kmeans(data,initial)
                    np.testing.assert_allclose(result.outputs['centroids'],centers)
                    np.testing.assert_allclose(result.outputs['distortion'],distortion)
                called.add(name)
        self.assertEqual(len(called),12)

    def test_every_hierarchy_overload(self):
        x,y,z,z0,r,monocrit,labels=self.x,self.y,self.z,self.z0,self.r,self.monocrit,self.labels
        raw=self.groups['cluster_hierarchy'];called=set();n=len(x)
        for name,spec in raw._specs.items():
            with self.subTest(name=name):
                options={}
                for arg,info in spec['metadata'].items():
                    if info['intent']=='out':
                        for j in range(1,info['rank']+1):options['n_'+arg+str(j)]=25
                    elif arg in ('z','y','x','r'):options[arg]={'z':z,'y':y,'x':x,'r':r}[arg]
                    elif arg=='mlab':options[arg]=h.to_mlab_linkage(z0)
                    elif arg=='labels':options[arg]=labels
                    elif arg=='labels1':options[arg]=labels
                    elif arg=='labels2':options[arg]=labels*3+4
                    elif arg=='threshold':options[arg]=3 if info['category']=='integer' else 3.
                    elif arg=='max_clusters':options[arg]=2
                    elif arg=='criterion':options[arg]=monocrit if info['rank'] else 'distance'
                    elif arg=='monocrit':options[arg]=monocrit
                    elif arg=='n_clusters':options[arg]=np.array([2,3],np.intc)
                    elif arg=='height':options[arg]=None
                    elif arg=='column':options[arg]=3
                    elif arg=='depth':options[arg]=2
                    elif arg=='method':options[arg]='average'
                    elif arg=='metric':options[arg]='euclidean'
                result=getattr(raw,name)(**options)
                self.assertEqual(result.status,0);self.assertEqual(result.outputs.get('native_code',0),0)
                actual=result.outputs.get('values')
                if isinstance(actual,np.ndarray):
                    actual=actual[tuple(slice(0,int(result.outputs['used_values'+str(j)])) for j in range(1,actual.ndim+1))]
                if name.endswith(('_condensed','_observations')) and not name.startswith('optimal_'):
                    method='average' if name.startswith('linkage') else name.split('_')[0]
                    expected=h.linkage(y,method=method);expected[:,:2]+=1
                    np.testing.assert_allclose(actual,expected,rtol=3e-12,atol=3e-12)
                elif name.startswith('optimal_'):
                    value=actual.copy();value[:,:2]-=1
                    np.testing.assert_allclose(h.cophenet(value),h.cophenet(z0),rtol=3e-12,atol=3e-12)
                    leaves=h.leaves_list(value);expected=h.leaves_list(h.optimal_leaf_ordering(z0,y));d=squareform(y)
                    np.testing.assert_allclose(np.sum(d[leaves[:-1],leaves[1:]]),np.sum(d[expected[:-1],expected[1:]]),rtol=3e-12,atol=3e-12)
                elif name=='cophenetic_correlation':np.testing.assert_allclose(actual,h.cophenet(z0,y)[0])
                elif name=='cophenetic_distances':np.testing.assert_allclose(actual,h.cophenet(z0))
                elif name=='correspond':self.assertEqual(actual,h.correspond(z0,y))
                elif name=='cut_tree':
                    partition(actual[:,0],h.cut_tree(z0,n_clusters=[2])[:,0]);partition(actual[:,1],h.cut_tree(z0,n_clusters=[3])[:,0])
                elif name=='dendrogram':
                    expected=h.dendrogram(z0,no_plot=True)
                    for field in ('icoord','dcoord'):
                        count=tuple(int(result.outputs['used_'+field+str(j)]) for j in (1,2))
                        np.testing.assert_allclose(result.outputs[field][:count[0],:count[1]],expected[field])
                    np.testing.assert_array_equal(result.outputs['leaves'][:n],np.array(expected['leaves'])+1)
                elif name.startswith('fclusterdata'):partition(actual,h.fclusterdata(x,3.,criterion='distance',method='average'))
                elif name.startswith('fcluster'):
                    criterion='maxclust_monocrit' if name=='fcluster_maxclust_monocrit' else 'monocrit' if name=='fcluster_monocrit' else 'maxclust' if name=='fcluster_maxclust' else 'inconsistent' if name=='fcluster_inconsistent' else 'distance'
                    partition(actual,h.fcluster(z0,2 if 'maxclust' in criterion else 3.,criterion=criterion,R=r,monocrit=monocrit))
                elif name=='from_mlab_linkage':np.testing.assert_allclose(actual,z)
                elif name=='inconsistent':np.testing.assert_allclose(actual,r)
                elif name in ('is_isomorphic','is_monotonic','is_valid_im','is_valid_linkage'):self.assertTrue(actual)
                elif name=='leaders':
                    leaders,clusters=h.leaders(z0,labels)
                    self.assertEqual(set(map(tuple,actual.astype(int))),set(zip(leaders+1,clusters)))
                elif name=='leaves_list':np.testing.assert_array_equal(actual,h.leaves_list(z0)+1)
                elif name=='maxdists':np.testing.assert_allclose(actual,monocrit)
                elif name=='maxinconsts':np.testing.assert_allclose(actual,h.maxinconsts(z0,r))
                elif name=='maxrstat':np.testing.assert_allclose(actual,h.maxRstat(z0,r,2))
                elif name=='num_obs_linkage':self.assertEqual(actual,n)
                elif name=='to_mlab_linkage':np.testing.assert_allclose(actual,h.to_mlab_linkage(z0))
                elif name=='to_tree':
                    _,nodes=h.to_tree(z0,rd=True);self.assertEqual(result.outputs['nodes_used'],2*n-1)
                    parents=np.zeros(2*n-1,int)
                    for i,node in enumerate(nodes):
                        for field,expected in [('id',node.id+1),('left',0 if node.left is None else node.left.id+1),
                            ('right',0 if node.right is None else node.right.id+1),('count',node.count),('distance',node.dist)]:
                            np.testing.assert_allclose(result.outputs[field][i],expected)
                        if node.left:parents[node.left.id]=node.id+1;parents[node.right.id]=node.id+1
                    np.testing.assert_array_equal(result.outputs['parent'][:2*n-1],parents)
                else:self.fail('unreviewed '+name)
                called.add(name)
        self.assertEqual(len(called),46)

    def test_numpy_vq_and_seeded_replay(self):
        source=np.array([-2.,-1.,0.,4.,5.,6.]);matrix=np.column_stack([source,source*2])
        for x in (source,matrix,matrix[::-1],matrix.astype('>f8')):
            with self.subTest(shape=x.shape,dtype=x.dtype):
                np.testing.assert_allclose(self.vq.whiten(x),vq.whiten(x))
                initial=x[[0,-1]]
                expected=vq.vq(x,initial);actual=self.vq.vq(x,initial)
                np.testing.assert_array_equal(actual[0],expected[0]);np.testing.assert_allclose(actual[1],expected[1])
                centers,labels=self.vq.kmeans2(x,initial,minit='matrix')
                a,b=vq.kmeans2(np.asarray(x,dtype=np.float64),np.asarray(initial,dtype=np.float64),minit='matrix')
                np.testing.assert_allclose(centers,a);np.testing.assert_array_equal(labels,b)
                centers,distortion=self.vq.kmeans(x,initial)
                a,b=vq.kmeans(np.asarray(x,dtype=np.float64),np.asarray(initial,dtype=np.float64))
                np.testing.assert_allclose(centers,a);np.testing.assert_allclose(distortion,b)
        for method in ('random','points','++'):
            state=self.stream(123);before=state.state
            first=self.vq.kmeans2(matrix,2,minit=method,state=state);after=state.state
            state.set_state(before);second=self.vq.kmeans2(matrix,2,minit=method,state=state)
            np.testing.assert_array_equal(first[0],second[0]);np.testing.assert_array_equal(first[1],second[1])
            np.testing.assert_array_equal(state.state,after)
            self.assertFalse(np.array_equal(before,after))
        with self.assertWarns(RuntimeWarning):
            centers,labels=self.vq.kmeans2(matrix,np.array([matrix[0],matrix[0]]),missing='warn')
        self.assertEqual(centers.shape,(2,2));self.assertEqual(labels.shape,(len(matrix),))
        with self.assertRaises(ValueError):self.vq.kmeans2(matrix,np.array([matrix[0],matrix[0]]),missing='raise')
        for call in (lambda:self.vq.kmeans2(matrix,2),lambda:self.vq.kmeans(matrix,2),
                     lambda:self.vq.kmeans2(matrix,20,state=self.stream()),
                     lambda:self.vq.vq(matrix,np.ones((2,3))),lambda:self.vq.whiten(matrix+1j)):
            with self.assertRaises((TypeError,ValueError)):call()

    def test_numpy_hierarchy_methods_and_index_conventions(self):
        x,y,z,r=self.x,self.y,self.z0,self.r
        for data in (x,x[::-1],x.astype('>f8'),y):
            for method in ('single','complete','average','weighted','centroid','median','ward'):
                expected=h.linkage(data,method=method)
                np.testing.assert_allclose(getattr(self.h,method)(data),expected,rtol=3e-12,atol=3e-12)
                np.testing.assert_allclose(self.h.linkage(data,method=method),expected,rtol=3e-12,atol=3e-12)
        for criterion,t in (('inconsistent',1.),('distance',3.),('maxclust',2),('monocrit',3.),('maxclust_monocrit',2)):
            for supplied in (None,r):
                actual=self.h.fcluster(z,t,criterion=criterion,R=supplied,monocrit=self.monocrit)
                partition(actual,h.fcluster(z,t,criterion=criterion,R=supplied,monocrit=self.monocrit))
                self.assertGreaterEqual(actual.min(),1)
        for t in (1,1.):
            partition(self.h.fcluster(z,t),h.fcluster(z,t))
            partition(self.h.fclusterdata(x,t,method='average'),h.fclusterdata(x,t,method='average'))
        for name,options,criterion,t in (
            ('fcluster_distance',dict(threshold=3.),'distance',3.),
            ('fcluster_maxclust',dict(max_clusters=2),'maxclust',2),
            ('fcluster_monocrit',dict(criterion=self.monocrit,threshold=3.),'monocrit',3.),
            ('fcluster_maxclust_monocrit',dict(criterion=self.monocrit,max_clusters=2),'maxclust_monocrit',2),
            ('fcluster_inconsistent',dict(threshold=1.,R=r),'inconsistent',1.)):
            partition(getattr(self.h,name)(z,**options),h.fcluster(z,t,criterion=criterion,R=r,monocrit=self.monocrit))
        np.testing.assert_allclose(self.h.inconsistent(z),r)
        np.testing.assert_allclose(self.h.maxdists(z),h.maxdists(z))
        np.testing.assert_allclose(self.h.maxinconsts(z,r),h.maxinconsts(z,r))
        for i in range(4):np.testing.assert_allclose(self.h.maxRstat(z,r,i),h.maxRstat(z,r,i))
        actual=self.h.cophenet(z,y);expected=h.cophenet(z,y)
        np.testing.assert_allclose(actual[0],expected[0]);np.testing.assert_allclose(actual[1],expected[1])
        np.testing.assert_allclose(self.h.cophenetic_distances(z),expected[1])
        np.testing.assert_allclose(self.h.cophenetic_correlation(z,y),expected[0])
        np.testing.assert_array_equal(self.h.leaves_list(z),h.leaves_list(z))
        for options in ({},{'n_clusters':[2,3]},{'height':[2.,4.]},{'n_clusters':[]}):
            actual=self.h.cut_tree(z,**options)
            if options.get('n_clusters')==[]:self.assertEqual(actual.shape,(len(x),0));continue
            expected=h.cut_tree(z,**options)
            self.assertEqual(actual.shape,expected.shape)
            for i in range(actual.shape[1]):partition(actual[:,i],expected[:,i])
            if actual.size:self.assertGreaterEqual(actual.min(),0)
        for data in (x,y):
            actual=self.h.optimal_leaf_ordering(z,data)
            d=squareform(y);a=h.leaves_list(actual);b=h.leaves_list(h.optimal_leaf_ordering(z,data))
            np.testing.assert_allclose(np.sum(d[a[:-1],a[1:]]),np.sum(d[b[:-1],b[1:]]))
        root,nodes=self.h.to_tree(z,rd=True);reference=h.to_tree(z)
        self.assertEqual(root.id,reference.id);self.assertEqual(root.pre_order(),reference.pre_order())
        self.assertIsNone(root.parent);self.assertEqual(len(nodes),2*len(x)-1)
        for node in nodes:
            self.assertEqual(node.get_count(),node.count)
            if node.left:self.assertIs(node.left.parent,node);self.assertIs(node.right.parent,node)
        for count_sort,distance_sort in ((False,False),(True,False),('descending',False),(False,'ascending')):
            actual=self.h.dendrogram(z,count_sort=count_sort,distance_sort=distance_sort)
            expected=h.dendrogram(z,count_sort=count_sort,distance_sort=distance_sort,no_plot=True)
            for field in ('leaves','icoord','dcoord'):np.testing.assert_allclose(actual[field],expected[field])
        actual=self.h.leaders(z,self.labels);expected=h.leaders(z,self.labels)
        self.assertEqual(set(zip(*actual)),set(zip(*expected)))
        np.testing.assert_allclose(self.h.from_mlab_linkage(self.h.to_mlab_linkage(z)),z)
        self.assertTrue(self.h.correspond(z,y));self.assertEqual(self.h.num_obs_linkage(z),len(x))
        self.assertTrue(self.h.is_monotonic(z));self.assertTrue(self.h.is_isomorphic(self.labels,3*self.labels+1))

    def test_validation_capacities_concurrency_and_contract_inventory(self):
        for group in GROUPS:
            entries=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())['entries']
            self.assertEqual(set(self.groups[group]._specs),{e['name'] for e in entries})
        for bad in (np.ones(3),np.ones((2,3)),np.full((2,4),np.nan)):
            self.assertFalse(self.h.is_valid_linkage(bad))
            with self.assertRaises(ValueError):self.h.is_valid_linkage(bad,throw=True)
        self.assertTrue(self.h.is_valid_linkage(self.z0));self.assertTrue(self.h.is_valid_im(self.r))
        with self.assertWarns(RuntimeWarning):self.h.is_valid_im(np.ones(3),warning=True)
        with self.assertRaises(ValueError):self.h.dendrogram(self.z0,no_plot=False)
        raw=self.groups['cluster_hierarchy']
        result=raw.to_tree(self.z,n_id1=1,n_left1=9,n_right1=9,n_parent1=9,n_count1=9,n_distance1=9)
        self.assertEqual(result.status,9);self.assertEqual(result.outputs['nodes_used'],9)
        def work(seed):
            state=self.stream(seed);centers,_=self.vq.kmeans2(self.x,2,minit='++',state=state)
            actual=self.h.linkage(self.x,method='average');root=self.h.to_tree(actual)
            return centers,state.state,root.pre_order(),actual
        expected=[work(i) for i in range(8)]
        with ThreadPoolExecutor(max_workers=4) as pool:actual=list(pool.map(work,range(8)))
        for a,b in zip(actual,expected):
            for left,right in zip(a,b):np.testing.assert_array_equal(left,right)

    def test_strict_c_cpp_tree_and_serialized_state_clients(self):
        if not shutil.which('gcc'):self.skipTest('GCC required')
        def call(group,name,values):
            symbol='scifort_'+group+'_'+name
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            parameters=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1])
            return symbol+'('+','.join(values[n] for n in parameters)+');'
        tree=dict(n_z1='2',n_z2='4',z='z',status='&status',nodes_used='&used',
            id='ids',left='left',right='right',parent='parent',count='counts',distance='distance')
        tree.update({'n_'+name+'1':'5' for name in ('id','left','right','parent','count','distance')})
        km=dict(n_obs1='6',n_centroids1='2',obs='x',k='2',centroids='centers',distortion='&distortion',
            status='&status',state='state',native_code='&code',used_centroids1='&used',
            has_restarts='1',restarts='3',has_threshold='1',threshold='1e-5',
            has_max_iterations='1',max_iterations='20')
        text='''#include "scifort_generated_cluster_vq.h"
#include "scifort_generated_cluster_hierarchy.h"
#include <math.h>
int main(void){
 int status,used,code,ids[5],left[5],right[5],parent[5],counts[5];
 double z[8]={1,3,2,4,2,5,2,3},distance[5];
 double x[6]={-2,-1,0,4,5,6},centers[2]={77,77},distortion;
 int64_t state[6]={12345,12345,12345,12345,12345,12345};
'''+call('cluster_hierarchy','to_tree',tree)+'''
 if(status||used!=5||ids[4]!=5||counts[4]!=3||left[4]!=3||right[4]!=4)return 1;
 if(parent[0]!=4||parent[1]!=4||parent[2]!=5||parent[3]!=5||parent[4]!=0)return 2;
 if(distance[3]!=2||distance[4]!=5)return 3;
'''+call('cluster_hierarchy','to_tree',dict(tree,n_id1='4'))+'''
 if(status!=9||used!=5)return 4;
'''+call('cluster_vq','kmeans_vector_count',km)+'''
 if(status||code||used!=2)return 5;
 if(fabs(centers[0]+centers[1]-4)>1e-12||fabs(centers[0]*centers[1]+5)>1e-12)return 6;
 if(fabs(distortion-2./3.)>1e-12)return 7;
 state[0]=-1;centers[0]=77;centers[1]=77;
'''+call('cluster_vq','kmeans_vector_count',km)+'''
 if(status!=3||state[0]!=-1||centers[0]!=77||centers[1]!=77)return 8;
'''+call('cluster_vq','kmeans_vector_count',dict(km,has_restarts='2'))+'''
 if(status!=9||state[0]!=-1||centers[0]!=77||centers[1]!=77)return 9;
 return 0;
}
'''
        source=self.folder/'cluster_client.c';source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            executable=self.folder/(compiler+'_cluster_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-lm','-o',executable],cwd=self.folder)
            fixture.run([executable],cwd=self.folder,env=self.environment)


NATIVE_STREAM_SOURCE='''program reference
use scifort_kinds,only:dp
use scifort_random,only:rng_state,rng_seed,rng_get_state
use scifort_cluster_vq,only:kmeans2,kmeans
use iso_fortran_env,only:int64
implicit none
type(rng_state)::state
real(dp)::obs(6,2),distortion
real(dp),allocatable::centers(:,:),vector(:)
integer,allocatable::labels(:)
integer(int64)::saved(6)
integer::mode,status
character(len=4)::argument
call get_command_argument(1,argument)
read(argument,*)mode
obs=reshape([-2._dp,-1._dp,0._dp,4._dp,5._dp,6._dp, &
             -2._dp,-1._dp,0._dp,4._dp,5._dp,6._dp],[6,2])
call rng_seed(state,123_int64)
distortion=0
select case(mode)
case(1)
call kmeans2(obs,2,centers,labels,status,state=state,init='++')
case(2)
call kmeans2(obs(:,1),2,vector,labels,status,state=state,init='++')
centers=reshape(vector,[size(vector),1])
case(3)
call kmeans(obs,2,centers,distortion,status,state,restarts=3)
allocate(labels(0))
case(4)
call kmeans(obs(:,1),2,vector,distortion,status,state,restarts=3)
centers=reshape(vector,[size(vector),1])
allocate(labels(0))
end select
call rng_get_state(state,saved)
print *,status,size(centers,1),size(centers,2),size(labels),distortion
print *,centers
print *,labels
print *,saved
end program
'''

if __name__=='__main__':unittest.main()
