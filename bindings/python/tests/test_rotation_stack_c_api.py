# SPDX-License-Identifier: MIT
"""All deterministic rotation-stack overloads and borrowed native object lists."""
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.spatial.transform import Rotation
from scifort import _generated
from build_library import ROOT
import test_spatial_transform_c_api as base
import test_quadrature_c_api as fixture


class RotationStackTests(unittest.TestCase):
    roots=base.TransformTests.roots+('src/c_api/generated/spatial_rotation_stack_generated.f90',)
    build_label='rotation-stack-c-api'
    setup_fixture=base.TransformTests.setup_fixture
    handle=base.TransformTests.handle
    result=base.TransformTests.result

    @classmethod
    def setUpClass(cls):
        base.TransformTests.setUpClass.__func__(cls)
        cls.rotstack=_generated.Spatial_rotation_stack(cls.library)

    def data(self,name,handle,shape=None,**options):
        if shape is not None:options.update({'n_values'+str(i+1):n for i,n in enumerate(shape)})
        return self.result(self.rotstack,name,handle,**options)['values']

    def test_every_deterministic_rotation_stack_overload(self):
        stack,other,out=[self.handle('rotation_stack') for _ in range(3)]
        single=self.handle('rotation')
        rv=np.array([[.2,-.1,.3],[-.3,.4,.1],[.1,.2,-.2]])
        expected=Rotation.from_rotvec(rv)
        called=set()
        cases=dict(identity=(dict(n=3),Rotation.identity(3)),
            from_quat=(dict(quats=expected.as_quat()),expected),
            from_rotvec=(dict(rotvecs=rv),expected),
            from_matrix=(dict(matrices=expected.as_matrix()),expected),
            from_mrp=(dict(mrps=expected.as_mrp()),expected),
            from_euler=(dict(seq='zyx',angles=expected.as_euler('zyx')),expected),
            from_davenport=(dict(axes=np.eye(3),order='e',angles=expected.as_euler('xyz')),expected))
        for name,(options,want) in cases.items():
            self.result(self.rotstack,name,destination=stack,**options)
            np.testing.assert_allclose(self.data('as_matrix',stack,(3,3,3)),want.as_matrix(),rtol=3e-13,atol=5e-14)
            called.add(name)
        handles=[self.handle('rotation') for _ in rv]
        for handle,vector in zip(handles,rv):self.result(self.rotation,'from_rotvec',vector,destination=handle)
        self.result(self.rotstack,'from_rotations',handles,destination=stack)
        np.testing.assert_allclose(self.data('as_matrix',stack,(3,3,3)),expected.as_matrix(),rtol=3e-13,atol=5e-14)
        called.add('from_rotations')
        for name,shape,options,want in (
                ('as_quat',(3,4),dict(canonical=True),expected.as_quat(canonical=True)),
                ('as_rotvec',(3,3),dict(degrees=True),expected.as_rotvec(degrees=True)),
                ('as_mrp',(3,3),{},expected.as_mrp()),
                ('magnitude',(3,),{},expected.magnitude())):
            np.testing.assert_allclose(self.data(name,stack,shape,**options),want,rtol=3e-13,atol=5e-14)
            called.add(name)
        self.assertEqual(self.data('get_size',stack),3);self.assertEqual(self.data('valid',stack),1)
        self.result(self.rotstack,'at',stack,2,destination=single)
        np.testing.assert_allclose(self.result(self.rotation,'as_matrix',single)['values'],expected[1].as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'slice',stack,[3,1,3],destination=other)
        np.testing.assert_allclose(self.data('as_matrix',other,(3,3,3)),expected[[2,0,2]].as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'concatenate',[stack,other,stack],destination=out)
        np.testing.assert_allclose(self.data('as_matrix',out,(9,3,3)),np.concatenate([expected.as_matrix(),expected[[2,0,2]].as_matrix(),expected.as_matrix()]),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'inverse',stack,destination=out)
        np.testing.assert_allclose(self.data('as_matrix',out,(3,3,3)),expected.inv().as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'from_rotvec',rv[:1],destination=other)
        self.result(self.rotstack,'compose_stack',stack,other,destination=out)
        np.testing.assert_allclose(self.data('as_matrix',out,(3,3,3)),(expected*expected[0]).as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'compose_rotation',stack,single,destination=out)
        np.testing.assert_allclose(self.data('as_matrix',out,(3,3,3)),(expected*expected[1]).as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'power',stack,.5,destination=out)
        np.testing.assert_allclose(self.data('as_matrix',out,(3,3,3)),(expected**.5).as_matrix(),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'mean',stack,weights=[1.,2.,3.],destination=single)
        np.testing.assert_allclose(self.result(self.rotation,'as_matrix',single)['values'],expected.mean(weights=[1.,2.,3.]).as_matrix(),rtol=3e-13,atol=5e-14)
        vector=np.array([1.,2.,3.]);vectors=np.array([[1.,2.,3.],[2.,3.,1.],[-1.,.5,2.]])
        np.testing.assert_allclose(self.data('apply_vector',stack,(3,3),vector=vector),expected.apply(vector),rtol=3e-13,atol=5e-14)
        np.testing.assert_allclose(self.data('apply_vectors',stack,(3,3),vectors=vectors,inverse=True),expected.apply(vectors,inverse=True),rtol=3e-13,atol=5e-14)
        self.result(self.rotstack,'from_matrix',expected.as_matrix(),destination=other)
        np.testing.assert_array_equal(self.data('approx_equal',stack,(3,),other=other),[True]*3)
        for name,options,sequence in (
                ('as_euler',dict(seq='xyz'),'xyz'),
                ('as_davenport',dict(axes=np.eye(3),order='extrinsic'),'xyz')):
            result=self.result(self.rotstack,name,stack,n_values1=3,n_values2=3,n_gimbal_lock1=3,**options)
            self.assertEqual(result['used_gimbal_lock1'],3)
            np.testing.assert_array_equal(result['gimbal_lock'],[False]*3)
            np.testing.assert_allclose(Rotation.from_euler(sequence,result['values']).as_matrix(),expected.as_matrix(),rtol=3e-13,atol=5e-14)
        called.update(('as_matrix','get_size','valid','at','slice','concatenate','inverse','compose_stack','compose_rotation','power','mean','apply_vector','apply_vectors','approx_equal','as_euler','as_davenport'))
        self.assertEqual(called,set(self.rotstack._specs))

    def test_empty_stacks_borrowing_failure_and_joint_capacities(self):
        stack,out=[self.handle('rotation_stack') for _ in range(2)]
        single=self.handle('rotation')
        self.result(self.rotstack,'identity',0,destination=stack)
        self.assertEqual(self.data('valid',stack),1);self.assertEqual(self.data('get_size',stack),0)
        self.assertEqual(self.data('as_matrix',stack,(0,3,3)).shape,(0,3,3))
        self.result(self.rotstack,'concatenate',[],destination=out)
        self.assertEqual(self.data('get_size',out),0)
        self.assertEqual(self.rotstack.from_rotations([],destination=out).status,1)
        self.result(self.rotstack,'from_rotations',[single,single],destination=stack)
        self.result(self.rotstack,'mean',stack,destination=single)
        np.testing.assert_allclose(self.result(self.rotation,'as_matrix',single)['values'],np.eye(3),rtol=3e-13,atol=5e-14)
        self.assertEqual(self.rotstack.concatenate([stack],destination=stack).status,9)
        self.assertEqual(self.rotation.mean([single],destination=single).status,9)
        before=self.data('as_matrix',stack,(2,3,3)).copy()
        self.assertEqual(self.rotstack.from_quat([[0.,0.,0.,0.]],destination=stack).status,1)
        np.testing.assert_array_equal(self.data('as_matrix',stack,(2,3,3)),before)
        for name,options in (('as_euler',dict(seq='xyz')),('as_davenport',dict(axes=np.eye(3),order='e'))):
            result=getattr(self.rotstack,name)(stack,n_values1=2,n_values2=3,n_gimbal_lock1=1,**options)
            self.assertEqual(result.status,9)
            self.assertEqual(result.outputs['used_gimbal_lock1'],2)
            self.assertEqual(result.outputs['used_values1'],2)
            np.testing.assert_array_equal(result.outputs['values'],np.zeros((2,3)))
        self.assertEqual(self.rotstack.mean(stack,weights=[0.,0.],destination=single).status,1)
        with self.assertRaises((TypeError,ValueError)):
            self.rotstack.from_rotations([stack],destination=out)
        single.close()
        with self.assertRaises(ValueError):self.rotstack.from_rotations([single],destination=out)

    def test_rotation_stack_layout_gimbal_and_index_failures(self):
        stack=self.handle('rotation_stack');out=self.handle('rotation_stack')
        angles=np.array([[10.,90.,30.],[12.,20.,30.]])
        for data in (angles,angles.astype('>f8'),np.repeat(angles,2,axis=0)[::2]):
            self.result(self.rotstack,'from_euler','xyz',data,degrees=True,destination=stack)
            np.testing.assert_allclose(self.data('as_matrix',stack,(2,3,3)),Rotation.from_euler('xyz',angles,degrees=True).as_matrix(),rtol=3e-13,atol=5e-14)
        r=self.result(self.rotstack,'as_euler',stack,'xyz',degrees=True,n_values1=2,n_values2=3,n_gimbal_lock1=2)
        np.testing.assert_array_equal(r['gimbal_lock'],[True,False]);self.assertEqual(r['values'][0,2],0.)
        self.assertEqual(self.rotstack.slice(stack,[0],destination=out).status,1)
        self.result(self.rotstack,'slice',stack,np.array([],dtype=np.intc),destination=out)
        self.assertEqual(self.data('get_size',out),0)
        self.assertEqual(self.rotstack.apply_vectors(stack,[[1.,2.]],n_values1=2,n_values2=3).status,1)

    def test_c_cpp_borrowed_rotation_lists(self):
        if not shutil.which('gcc'):self.skipTest('GCC required')
        groups=base.GROUPS+('spatial_rotation_stack',)
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in groups)
        def call(symbol,**changes):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(n_rotations1='2',rotations='items',destination='stack',status='&status',self='stack',values='&count',
                n_stacks1='1',stacks='lists')
            values.update(changes);return symbol+'('+','.join(values[n] for n in names)+');'
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in groups)+'\n'
        text+='int main(void){void *rotation=0,*stack=0;void *items[2],*lists[1];int status,count;\n'
        text+='scifort_spatial_rotation_create(&rotation,&status);if(status)return 1;\n'
        text+='scifort_spatial_rotation_stack_create(&stack,&status);if(status)return 2;items[0]=rotation;items[1]=rotation;\n'
        text+=call('scifort_spatial_rotation_stack_from_rotations')+'if(status)return 3;\n'
        text+=call('scifort_spatial_rotation_stack_size')+'if(status||count!=2)return 4;\n'
        text+='items[1]=0;'+call('scifort_spatial_rotation_stack_from_rotations')+'if(status!=9)return 5;\n'
        text+='lists[0]=stack;'+call('scifort_spatial_rotation_stack_concatenate')+'if(status!=9)return 6;\n'
        text+='scifort_spatial_rotation_stack_destroy(&stack,&status);scifort_spatial_rotation_destroy(&rotation,&status);return status;}\n'
        source=self.folder/'rotation_stack_client.c';source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            exe=self.folder/(compiler+'_rotation_stack_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_native_object_array_agreement_and_concurrent_snapshots(self):
        source=self.folder/'rotation_array_reference.f90';source.write_text(NATIVE,encoding='ascii')
        exe=self.folder/'rotation_array_reference.exe'
        fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],cwd=self.folder)
        reference=np.array(fixture.run([exe],cwd=self.folder,env=self.environment).split(),dtype=float)
        handles=[self.handle('rotation') for _ in range(2)]
        vectors=np.array([[.2,-.1,.3],[-.3,.4,.1]])
        for handle,rv in zip(handles,vectors):self.result(self.rotation,'from_rotvec',rv,destination=handle)
        stack,out=[self.handle('rotation_stack') for _ in range(2)];mean=self.handle('rotation');rigid=self.handle('rigid_stack')
        self.result(self.rotstack,'from_rotations',handles,destination=stack)
        self.result(self.rotstack,'concatenate',[stack,stack],destination=out)
        quats=self.data('as_quat',out,(4,4),canonical=True)
        self.result(self.rotation,'mean',handles,weights=[1.,3.],destination=mean)
        qmean=self.result(self.rotation,'as_quat',mean,canonical=True)['values']
        angles=self.result(self.rotstack,'as_euler',stack,'xyz',n_values1=2,n_values2=3,n_gimbal_lock1=2)
        self.result(self.stack,'from_components',[[1.,2.,3.]],handles,destination=rigid)
        matrices=self.result(self.stack,'as_matrix',rigid,n_values1=2,n_values2=4,n_values3=4)['values']
        actual=np.r_[quats.ravel(order='F'),qmean,angles['values'].ravel(order='F'),
                     angles['gimbal_lock'].astype(int),matrices.ravel(order='F')]
        np.testing.assert_allclose(actual,reference,rtol=2e-14,atol=2e-14)
        def work(i):
            h=self.owner.rotation_stack_create().outputs['handle']
            try:
                order=handles if i%2==0 else handles[::-1]
                self.assertEqual(self.rotstack.from_rotations(order,destination=h).status,0)
                return self.data('as_matrix',h,(2,3,3))
            finally:h.close()
        with ThreadPoolExecutor(max_workers=4) as pool:
            for i,matrix in enumerate(pool.map(work,range(20))):
                expected=Rotation.from_rotvec(vectors if i%2==0 else vectors[::-1]).as_matrix()
                np.testing.assert_allclose(matrix,expected,rtol=3e-13,atol=5e-14)


NATIVE='''program rotation_array_reference
    use scifort_kinds, only: dp
    use scifort_spatial_transform, only: rotation_type,rotation_from_rotvec,rotation_mean
    use scifort_spatial_rotation_stack, only: rotation_stack_type,rotation_stack_from_rotations, &
        rotation_stack_concatenate
    use scifort_spatial_rigid_transform, only: rigid_transform_stack_type,rigid_stack_from_components
    implicit none
    type(rotation_type) :: rotations(2),mean
    type(rotation_stack_type) :: stack,out
    type(rigid_transform_stack_type) :: rigid
    real(dp) :: translations(1,3)
    real(dp),allocatable :: angles(:,:)
    logical,allocatable :: locks(:)
    integer :: status
    rotations(1)=rotation_from_rotvec([0.2_dp,-0.1_dp,0.3_dp])
    rotations(2)=rotation_from_rotvec([-0.3_dp,0.4_dp,0.1_dp])
    stack=rotation_stack_from_rotations(rotations,status)
    if(status/=0)stop 1
    out=rotation_stack_concatenate([stack,stack],status)
    if(status/=0)stop 2
    print *,out%as_quat(canonical=.true.)
    mean=rotation_mean(rotations,weights=[1.0_dp,3.0_dp],status=status)
    if(status/=0)stop 3
    print *,mean%as_quat(canonical=.true.)
    angles=stack%as_euler('xyz',gimbal_lock=locks,status=status)
    if(status/=0)stop 4
    print *,angles
    print *,merge(1,0,locks)
    translations(1,:)=[1.0_dp,2.0_dp,3.0_dp]
    rigid=rigid_stack_from_components(translations,rotations,status)
    if(status/=0)stop 5
    print *,rigid%as_matrix()
end program rotation_array_reference
'''
