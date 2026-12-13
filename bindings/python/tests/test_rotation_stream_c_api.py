# SPDX-License-Identifier: MIT
"""Explicit full-width rotation streams and caller-owned Slerp result arrays."""
from concurrent.futures import ThreadPoolExecutor
import re
import shutil
import unittest
import numpy as np
from scipy.spatial.transform import Rotation,Slerp
from scifort import _generated
from build_library import ROOT
import test_spatial_transform_c_api as base
import test_quadrature_c_api as fixture


class RotationStreamTests(unittest.TestCase):
    roots=base.TransformTests.roots+('src/c_api/generated/spatial_rotation_stack_generated.f90',
                                    'src/c_api/generated/spatial_rotation_rng_generated.f90')
    build_label='rotation-stream-c-api'
    setup_fixture=base.TransformTests.setup_fixture
    handle=base.TransformTests.handle
    result=base.TransformTests.result

    @classmethod
    def setUpClass(cls):
        base.TransformTests.setUpClass.__func__(cls)
        cls.rotstack=_generated.Spatial_rotation_stack(cls.library)
        cls.stream=_generated.Spatial_rotation_rng(cls.library)

    def seed(self,value):
        h=self.handle('rotation_rng');self.result(self.stream,'from_seed',value,destination=h);return h

    def test_all_stream_overloads_match_direct_native_full_width(self):
        source=self.folder/'rotation_stream_reference.f90';source.write_text(NATIVE,encoding='ascii')
        exe=self.folder/'rotation_stream_reference.exe'
        fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],cwd=self.folder)
        for seed in (-2**63,-2**63+1,-1,0,1,2**53+1,2**63-1):
            with self.subTest(seed=seed):
                wanted=np.array(fixture.run([exe,str(seed)],cwd=self.folder,env=self.environment).split(),dtype=float)
                h=self.seed(seed);r=self.handle('rotation');stack=self.handle('rotation_stack')
                self.assertTrue(self.result(self.stream,'valid',h)['values'])
                values=[self.result(self.stream,'uniform',h)['values'] for _ in range(3)]
                self.result(self.stream,'random_rotation',h,destination=r)
                values.extend(self.result(self.rotation,'as_quat',r,canonical=True)['values'])
                self.result(self.stream,'random_stack',4,h,destination=stack)
                values.extend(self.result(self.rotstack,'as_quat',stack,canonical=True,n_values1=4,n_values2=4)['values'].ravel(order='F'))
                values.append(self.result(self.stream,'uniform',h)['values'])
                np.testing.assert_allclose(values,wanted,rtol=2e-14,atol=2e-14)
        self.assertEqual(set(self.stream._specs),{'from_seed','valid','uniform','random_rotation','random_stack'})

    def test_stream_failure_rollback_empty_and_concurrency(self):
        state=self.handle('rotation_rng');r=self.handle('rotation');stack=self.handle('rotation_stack')
        self.assertFalse(self.result(self.stream,'valid',state)['values'])
        self.assertEqual(self.stream.uniform(state).status,1)
        self.assertEqual(self.stream.random_rotation(state,destination=r).status,1)
        self.result(self.stream,'from_seed',123,destination=state)
        control=self.seed(123)
        self.result(self.rotstack,'identity',2,destination=stack)
        self.assertEqual(self.stream.random_stack(-1,state,destination=stack).status,1)
        self.assertEqual(self.result(self.rotstack,'get_size',stack)['values'],2)
        self.result(self.stream,'random_stack',0,state,destination=stack)
        self.assertEqual(self.result(self.rotstack,'get_size',stack)['values'],0)
        self.assertEqual(self.result(self.stream,'uniform',state)['values'],self.result(self.stream,'uniform',control)['values'])
        for seed in (2**63,-2**63-1,1.5,True):
            with self.assertRaises((ValueError,TypeError,OverflowError)):
                self.stream.from_seed(seed,destination=state)
        with self.assertRaises((ValueError,TypeError)):
            self.stream.random_rotation(None,destination=r)
        def sample(seed):
            h=self.owner.rotation_rng_create().outputs['handle'];s=self.owner.rotation_stack_create().outputs['handle']
            try:
                self.assertEqual(self.stream.from_seed(seed,destination=h).status,0)
                self.assertEqual(self.stream.random_stack(12,h,destination=s).status,0)
                return self.result(self.rotstack,'as_quat',s,n_values1=12,n_values2=4)['values']
            finally:h.close();s.close()
        expected=sample(77)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual in pool.map(sample,[77]*12):np.testing.assert_array_equal(actual,expected)

    def test_slerp_object_slots_native_reference_and_failures(self):
        keys=[self.handle('rotation') for _ in range(3)]
        rv=np.array([[.2,-.1,.3],[-.3,.4,.1],[.1,.2,-.2]])
        for h,v in zip(keys,rv):self.result(self.rotation,'from_rotvec',v,destination=h)
        query=np.array([0.,.2,1.,1.5,2.]);outputs=[self.handle('rotation') for _ in range(len(query)+1)]
        wanted=Slerp([0.,1.,2.],Rotation.from_rotvec(rv))(query).as_matrix()
        result=self.result(self.rotation,'slerp_path',[0.,1.,2.],keys,query,outputs)
        self.assertEqual(result['used_values'],len(query))
        actual=np.array([self.result(self.rotation,'as_matrix',h)['values'] for h in outputs[:-1]])
        np.testing.assert_allclose(actual,wanted,rtol=3e-13,atol=5e-14)
        np.testing.assert_array_equal(self.result(self.rotation,'as_matrix',outputs[-1])['values'],np.eye(3))
        before=self.result(self.rotation,'as_quat',outputs[0])['values'].copy()
        r=self.rotation.slerp_path([0.,1.,2.],keys,query,outputs[:1]);self.assertEqual(r.status,9)
        self.assertEqual(r.outputs['used_values'],len(query))
        np.testing.assert_array_equal(self.result(self.rotation,'as_quat',outputs[0])['values'],before)
        for slots in ([outputs[0]]*len(query),keys[:1]+outputs[1:len(query)]):
            r=self.rotation.slerp_path([0.,1.,2.],keys,query,slots)
            self.assertEqual(r.status,9);self.assertEqual(r.outputs['used_values'],0)
        for times,queries in (([0.,0.,2.],query),([0.,1.,2.],[-1.]),([0.,1.,2.],[np.nan])):
            r=self.rotation.slerp_path(times,keys,queries,outputs)
            self.assertEqual(r.status,1);self.assertEqual(r.outputs['used_values'],0)
        self.assertEqual(self.result(self.rotation,'slerp_path',[0.,1.,2.],keys,[],[])['used_values'],0)
        outputs[-1].close()
        with self.assertRaises(ValueError):
            self.rotation.slerp_path([0.,1.,2.],keys,[0.],[outputs[-1]])

    def test_strict_c_cpp_seed_and_owned_stream_clients(self):
        if not shutil.which('gcc'):self.skipTest('GCC required')
        groups=base.GROUPS+('spatial_rotation_stack','spatial_rotation_rng')
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in groups)
        def call(symbol,**changes):
            names=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1])
            values=dict(seed='INT64_MIN',destination='state',self='state',status='&status',values='&value',rng='state',
                        n='3',n_values1='3',n_values2='4',n_times1='2',n_rotations1='2',n_query_times1='2',
                        times='times',rotations='keys',query_times='queries',used_values='&used',
                        has_canonical='1',canonical='1',has_scalar_first='0',scalar_first='0')
            values.update(changes);return symbol+'('+','.join(values[n] for n in names)+');'
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in groups)+'\n#include <stdint.h>\n'
        text+='int main(void){void *state=0,*rotation=0,*stack=0,*finish=0,*one=0,*two=0;double value,times[2]={0,1},queries[2]={0,1},reverse[2]={1,0},before[4],after[4];void *keys[2],*slots[2];int status,used,i;\n'
        text+='scifort_spatial_rotation_rng_create(&state,&status);if(status)return 1;\n'
        text+='scifort_spatial_rotation_create(&rotation,&status);scifort_spatial_rotation_stack_create(&stack,&status);\n'
        text+=call('scifort_spatial_rotation_rng_seed')+'if(status)return 2;\n'
        text+=call('scifort_spatial_rotation_rng_uniform')+'if(status||value<0||value>=1)return 3;\n'
        text+=call('scifort_spatial_rotation_rng_random_rotation',destination='rotation')+'if(status)return 4;\n'
        text+=call('scifort_spatial_rotation_rng_random_stack',destination='stack')+'if(status)return 5;\n'
        text+='scifort_spatial_rotation_create(&finish,&status);scifort_spatial_rotation_create(&one,&status);scifort_spatial_rotation_create(&two,&status);keys[0]=rotation;keys[1]=finish;slots[0]=one;slots[1]=two;\n'
        text+=call('scifort_spatial_rotation_slerp_path',n_values1='2',values='slots')+'if(status||used!=2)return 6;\n'
        text+=call('scifort_spatial_rotation_as_quat',self='one',n_values1='4',values='before')+'if(status)return 7;\n'
        text+=call('scifort_spatial_rotation_slerp_path',n_values1='1',values='slots',query_times='reverse')+'if(status!=9||used!=2)return 8;\n'
        text+=call('scifort_spatial_rotation_as_quat',self='one',n_values1='4',values='after')+'if(status)return 9;for(i=0;i<4;i++)if(before[i]!=after[i])return 10;\n'
        text+='scifort_spatial_rotation_destroy(&one,&status);scifort_spatial_rotation_destroy(&two,&status);scifort_spatial_rotation_destroy(&finish,&status);scifort_spatial_rotation_stack_destroy(&stack,&status);scifort_spatial_rotation_destroy(&rotation,&status);scifort_spatial_rotation_rng_destroy(&state,&status);return status;}\n'
        source=self.folder/'rotation_stream_client.c';source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            exe=self.folder/(compiler+'_rotation_stream_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


NATIVE='''program rotation_stream_reference
    use, intrinsic :: iso_fortran_env, only: int64
    use scifort_kinds, only: dp
    use scifort_spatial_transform, only: rotation_type
    use scifort_spatial_rotation_stack, only: rotation_rng_type, rotation_rng, &
        rotation_random,rotation_stack_type,rotation_stack_random
    implicit none
    type(rotation_rng_type) :: state
    type(rotation_type) :: r
    type(rotation_stack_type) :: stack
    integer(int64) :: seed
    integer :: status,i
    character(len=64) :: argument
    call get_command_argument(1,argument)
    read(argument,*,iostat=status)seed
    if(status/=0)stop 1
    state=rotation_rng(seed)
    do i=1,3
        print *,state%uniform()
    end do
    r=rotation_random(state,status)
    if(status/=0)stop 2
    print *,r%as_quat(canonical=.true.)
    stack=rotation_stack_random(4,state,status)
    if(status/=0)stop 3
    print *,stack%as_quat(canonical=.true.)
    print *,state%uniform()
end program rotation_stream_reference
'''
