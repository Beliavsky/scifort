# SPDX-License-Identifier: MIT
"""Generated owned rotation/rigid values, SciPy and structural references."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.spatial.transform import Rotation, Slerp
from build_library import ROOT
from scifort import _generated
import test_quadrature_c_api as fixture

GROUPS = ('spatial_transform_ownership', 'spatial_rotation', 'spatial_rigid', 'spatial_rigid_stack')


class TransformTests(unittest.TestCase):
    roots = ('src/c_api/generated/quadrature_generated.f90',) + tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label = 'spatial-transform-c-api'
    setup_fixture = staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups = {g: getattr(_generated, g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.owner = cls.groups[GROUPS[0]]
        cls.rotation = cls.groups[GROUPS[1]]
        cls.rigid = cls.groups[GROUPS[2]]
        cls.stack = cls.groups[GROUPS[3]]

    def handle(self, label):
        result = getattr(self.owner, label+'_create')()
        self.assertEqual(result.status, 0)
        handle = result.outputs['handle']
        self.addCleanup(handle.close)
        return handle

    def result(self, raw, name, *args, **kwargs):
        result = getattr(raw, name)(*args, **kwargs)
        self.assertEqual(result.status, 0, (name, result.status))
        return result.outputs

    def test_every_scalar_rotation_overload(self):
        r, other, out = [self.handle('rotation') for _ in range(3)]
        expected = Rotation.from_rotvec([.2, -.1, .3])
        cases = dict(identity=({}, Rotation.identity()),
            from_quat=(dict(quat=expected.as_quat()), expected),
            from_rotvec=(dict(rotvec=expected.as_rotvec()), expected),
            from_matrix=(dict(matrix=expected.as_matrix()), expected),
            from_euler=(dict(seq='xyz', angles=[.1, .2, .3]), Rotation.from_euler('xyz', [.1, .2, .3])),
            from_mrp=(dict(mrp=expected.as_mrp()), expected),
            from_davenport_axis=(dict(axis=[0., 0., 2.], order='e', angle=.3), Rotation.from_rotvec([0, 0, .3])),
            from_davenport_axes=(dict(axes=np.eye(3), order='extrinsic', angles=[.1, .2, .3]), Rotation.from_euler('xyz', [.1, .2, .3])))
        called = set()
        for name, (options, want) in cases.items():
            with self.subTest(name=name):
                self.result(self.rotation, name, destination=r, **options)
                got = self.result(self.rotation, 'as_matrix', r)['values']
                np.testing.assert_allclose(got, want.as_matrix(), rtol=2e-13, atol=3e-14)
                called.add(name)
        self.result(self.rotation, 'from_rotvec', [.2, -.1, .3], destination=r)
        self.result(self.rotation, 'from_rotvec', [-.3, .4, .1], destination=other)
        second = Rotation.from_rotvec([-.3, .4, .1])
        for name, options, want in (
                ('as_quat', dict(canonical=True), expected.as_quat(canonical=True)),
                ('as_rotvec', dict(degrees=True), expected.as_rotvec(degrees=True)),
                ('as_mrp', {}, expected.as_mrp()),
                ('apply', dict(vector=[1., 2., 3.], inverse=True), expected.apply([1., 2., 3.], inverse=True)),
                ('magnitude', {}, expected.magnitude()), ('valid', {}, 1)):
            np.testing.assert_allclose(self.result(self.rotation, name, r, **options)['values'], want,
                                       rtol=2e-13, atol=3e-14)
            called.add(name)
        for name, options, want in (
                ('inverse', {}, expected.inv()),
                ('compose', dict(other=other), expected*second)):
            self.result(self.rotation, name, r, destination=out, **options)
            np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', out)['values'],
                                       want.as_matrix(), atol=3e-14, rtol=3e-13)
            called.add(name)
        self.result(self.rotation, 'slerp', r, other, .4, destination=out)
        want = Slerp([0., 1.], Rotation.from_quat([expected.as_quat(), second.as_quat()]))(.4)
        np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', out)['values'], want.as_matrix(), atol=3e-14, rtol=3e-13)
        called.add('slerp')
        for name, options in (('as_euler', dict(seq='xyz')),
                              ('as_davenport', dict(axes=np.eye(3), order='extrinsic'))):
            values = self.result(self.rotation, name, r, **options)
            np.testing.assert_allclose(Rotation.from_euler('xyz', values['values']).as_matrix(),
                                       expected.as_matrix(), atol=3e-14, rtol=3e-13)
            self.assertEqual(values['gimbal_lock'], 0)
            called.add(name)
        called.add('as_matrix')
        self.result(self.rotation,'mean',[r,other],weights=[1.,2.],destination=out)
        np.testing.assert_allclose(self.result(self.rotation,'as_matrix',out)['values'],
            Rotation.from_quat([expected.as_quat(),second.as_quat()]).mean(weights=[1.,2.]).as_matrix(),
            rtol=3e-13,atol=5e-14)
        called.add('mean')
        result=self.result(self.rotation,'slerp_path',[0.,1.],[r,other],[.4],[out])
        self.assertEqual(result['used_values'],1)
        wanted=Slerp([0.,1.],Rotation.from_quat([expected.as_quat(),second.as_quat()]))(.4)
        np.testing.assert_allclose(self.result(self.rotation,'as_matrix',out)['values'],wanted.as_matrix(),rtol=3e-13,atol=5e-14)
        called.add('slerp_path')
        for name in ('align_vectors','align_vectors_sensitivity'):
            self.result(self.rotation,name,np.eye(3),np.eye(3),destination=out)
            np.testing.assert_allclose(self.result(self.rotation,'as_matrix',out)['values'],np.eye(3),atol=3e-14)
            called.add(name)
        self.assertEqual(called, set(self.rotation._specs))

    def test_rotation_enums_gimbal_flags_and_conventions(self):
        r = self.handle('rotation')
        cfg = json.loads((ROOT/'bindings/cabi_config/spatial_rotation.json').read_text())
        seqs = cfg['subroutines']['from_euler']['character_inputs']['seq']
        for seq in seqs:
            angles = np.arange(1, len(seq)+1)*11.
            self.result(self.rotation, 'from_euler', seq, angles, degrees=True, destination=r)
            np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', r)['values'],
                Rotation.from_euler(seq, angles[0] if len(seq)==1 else angles,
                                    degrees=True).as_matrix(), atol=3e-14, rtol=3e-13)
            if len(seq)==3:
                values = self.result(self.rotation, 'as_euler', r, seq, degrees=True)['values']
                np.testing.assert_allclose(Rotation.from_euler(seq, values, degrees=True).as_matrix(),
                    Rotation.from_euler(seq, angles, degrees=True).as_matrix(), atol=5e-14, rtol=3e-13)
        self.result(self.rotation, 'from_euler', 'xyz', [10., 90., 30.], degrees=True, destination=r)
        result = self.result(self.rotation, 'as_euler', r, 'xyz', degrees=True)
        self.assertEqual(result['gimbal_lock'], 1)
        self.assertEqual(result['values'][2], 0.)
        q = Rotation.from_rotvec([.3, .2, -.1]).as_quat()
        self.result(self.rotation, 'from_quat', np.r_[q[3], q[:3]], scalar_first=True, destination=r)
        np.testing.assert_allclose(self.result(self.rotation, 'as_quat', r, scalar_first=True)['values'], np.r_[q[3], q[:3]], rtol=3e-13)

    def test_every_scalar_rigid_overload(self):
        r = self.handle('rotation')
        self.result(self.rotation, 'from_rotvec', [.2, -.1, .3], destination=r)
        rot = Rotation.from_rotvec([.2, -.1, .3])
        matrix = np.eye(4); matrix[:3, :3] = rot.as_matrix(); matrix[:3, 3] = [1., 2., -3.]
        tf, other, out = [self.handle('rigid') for _ in range(3)]
        called = set()
        for name, options, want in (
                ('identity', {}, np.eye(4)),
                ('from_components', dict(translation=[1., 2., -3.], rotation=r), matrix),
                ('from_translation', dict(translation=[1., 2., -3.]), np.eye(4)+np.array([[0,0,0,1.],[0,0,0,2.],[0,0,0,-3.],[0,0,0,0]])),
                ('from_rotation', dict(rotation=r), np.block([[rot.as_matrix(), np.zeros((3,1))], [np.array([[0.,0.,0.,1.]])]])),
                ('from_matrix', dict(matrix=matrix), matrix)):
            self.result(self.rigid, name, destination=tf, **options)
            np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', tf)['values'], want, atol=3e-14, rtol=3e-13)
            called.add(name)
        for get, put, key in (('as_exp_coords','from_exp_coords','exp_coords'),
                              ('as_dual_quat','from_dual_quat','dual_quat')):
            data = self.result(self.rigid, get, tf)['values']
            self.result(self.rigid, put, destination=out, **{key:data})
            np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', out)['values'], matrix, atol=5e-14, rtol=3e-13)
            called.update((get, put))
        self.result(self.rigid, 'rotation', tf, destination=r)
        np.testing.assert_allclose(self.result(self.rotation, 'as_matrix', r)['values'], rot.as_matrix(), atol=3e-14, rtol=3e-13)
        np.testing.assert_array_equal(self.result(self.rigid, 'translation', tf)['values'], matrix[:3,3])
        self.assertEqual(self.result(self.rigid, 'valid', tf)['values'], 1)
        self.result(self.rigid, 'inverse', tf, destination=other)
        np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', other)['values'], np.linalg.inv(matrix), atol=5e-14, rtol=3e-13)
        self.result(self.rigid, 'compose', tf, other, destination=out)
        np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', out)['values'], np.eye(4), atol=5e-14, rtol=3e-13)
        self.result(self.rigid, 'power', tf, .5, destination=other)
        self.result(self.rigid, 'from_matrix', self.result(self.rigid, 'as_matrix', other)['values'], destination=out)
        self.result(self.rigid, 'compose', other, out, destination=tf)
        np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', tf)['values'], matrix, atol=6e-14, rtol=3e-13)
        points = np.array([[1., 2., 3.], [-1., .5, 2.]])
        expected = points @ matrix[:3,:3].T+matrix[:3,3]
        np.testing.assert_allclose(self.result(self.rigid, 'apply_vector', tf, points[0])['values'], expected[0], atol=5e-14, rtol=3e-13)
        np.testing.assert_allclose(self.result(self.rigid, 'apply_points', tf, points, n_values1=2, n_values2=3)['values'], expected, atol=5e-14, rtol=3e-13)
        called.update(('rotation','translation','valid','inverse','compose','power','apply_vector','apply_points','as_matrix'))
        self.assertEqual(called, set(self.rigid._specs))

    def test_every_numeric_rigid_stack_overload(self):
        stack, other, out = [self.handle('rigid_stack') for _ in range(3)]
        tf = self.handle('rigid')
        rot = Rotation.from_rotvec([[.2,0.,0.],[0.,.3,0.]])
        matrix = np.repeat(np.eye(4)[None], 2, axis=0)
        matrix[:,:3,:3] = rot.as_matrix();matrix[:,:3,3] = [[1.,2.,3.],[-1.,.5,2.]]
        self.result(self.stack, 'from_matrix', matrix, destination=stack)
        self.result(self.stack, 'from_matrix', matrix[:1], destination=other)
        called = {'from_matrix'}
        def data(name, h=stack, shape=None, **options):
            if shape:
                options.update({'n_values'+str(i+1):n for i,n in enumerate(shape)})
            return self.result(self.stack, name, h, **options)['values']
        np.testing.assert_allclose(data('as_matrix', shape=(2,4,4)), matrix, atol=3e-14, rtol=3e-13)
        for get,put,key,shape in (('as_exp_coords','from_exp_coords','coords',(2,6)),
                                  ('as_dual_quat','from_dual_quat','dqs',(2,8))):
            self.result(self.stack, put, destination=out, **{key:data(get, shape=shape)})
            np.testing.assert_allclose(data('as_matrix', out, (2,4,4)), matrix, atol=5e-14, rtol=3e-13)
            called.update((get,put))
        np.testing.assert_array_equal(data('translation', shape=(2,3)), matrix[:,:3,3])
        self.assertEqual(data('get_size'), 2);self.assertEqual(data('valid'), 1)
        self.result(self.stack, 'at', stack, 2, destination=tf)
        np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', tf)['values'], matrix[1], atol=3e-14, rtol=3e-13)
        self.result(self.stack, 'inverse', stack, destination=out)
        np.testing.assert_allclose(data('as_matrix', out, (2,4,4)), np.linalg.inv(matrix), atol=5e-14, rtol=3e-13)
        self.result(self.stack, 'compose_stack', stack, other, destination=out)
        np.testing.assert_allclose(data('as_matrix', out, (2,4,4)), matrix@matrix[0], atol=5e-14, rtol=3e-13)
        self.result(self.stack, 'compose_single', stack, tf, destination=out)
        np.testing.assert_allclose(data('as_matrix', out, (2,4,4)), matrix@matrix[1], atol=5e-14, rtol=3e-13)
        self.result(self.stack, 'power', stack, 0., destination=out)
        np.testing.assert_allclose(data('as_matrix', out, (2,4,4)), np.repeat(np.eye(4)[None],2,axis=0), atol=3e-14, rtol=3e-13)
        self.result(self.stack, 'mean', stack, weights=[1.,2.], destination=tf)
        expected = np.eye(4);expected[:3,:3] = rot.mean(weights=[1.,2.]).as_matrix()
        expected[:3,3] = np.average(matrix[:,:3,3], axis=0, weights=[1.,2.])
        np.testing.assert_allclose(self.result(self.rigid, 'as_matrix', tf)['values'], expected, atol=5e-14, rtol=3e-13)
        point = np.array([1.,2.,3.]);want = np.einsum('nij,j->ni',matrix[:,:3,:3],point)+matrix[:,:3,3]
        np.testing.assert_allclose(data('apply_vector', vector=point, shape=(2,3)), want, atol=5e-14, rtol=3e-13)
        np.testing.assert_allclose(data('apply_points', points=point[None], shape=(2,3)), want, atol=5e-14, rtol=3e-13)
        called.update(('as_matrix','translation','get_size','valid','at','inverse','compose_stack','compose_single','power','mean','apply_vector','apply_points'))
        rotations=[self.handle('rotation') for _ in range(2)]
        for handle,m in zip(rotations,matrix):
            self.result(self.rotation,'from_matrix',m[:3,:3],destination=handle)
        self.result(self.stack,'from_components',matrix[:,:3,3],rotations,destination=out)
        np.testing.assert_allclose(data('as_matrix',out,(2,4,4)),matrix,rtol=3e-13,atol=5e-14)
        called.add('from_components')
        self.assertEqual(called,set(self.stack._specs))

    def test_failure_rollback_lifetime_types_capacity_and_concurrency(self):
        r = self.handle('rotation');tf = self.handle('rigid');stack = self.handle('rigid_stack')
        self.result(self.rotation, 'from_rotvec', [.2,.1,.3], destination=r)
        original = self.result(self.rotation, 'as_matrix', r)['values'].copy()
        for vector in (np.array([.2,9.,.1,9.,.3,9.])[::2],
                       np.array([.2,.1,.3],dtype='>f8')):
            self.result(self.rotation,'from_rotvec',vector,destination=r)
            np.testing.assert_allclose(self.result(self.rotation,'as_matrix',r)['values'],
                                       original,rtol=2e-14,atol=2e-14)
        for value in ([0.,0.,0.,0.], [np.nan,0.,0.,1.], [1.,2.]):
            self.assertEqual(self.rotation.from_quat(value,destination=r).status,1)
            np.testing.assert_array_equal(self.result(self.rotation,'as_matrix',r)['values'],original)
        self.assertEqual(self.rotation.inverse(r,destination=r).status,9)
        with self.assertRaises((TypeError,ValueError)):
            self.rotation.inverse(tf,destination=r)
        self.assertEqual(self.stack.valid(stack).outputs['values'],0)
        self.assertEqual(self.stack.as_matrix(stack).status,1)
        self.assertEqual(self.stack.from_matrix(np.empty((0,4,4)),destination=stack).status,1)
        self.result(self.stack,'from_matrix',np.eye(4)[None],destination=stack)
        result = self.stack.as_matrix(stack,n_values1=0,n_values2=4,n_values3=4)
        self.assertEqual(result.status,9);self.assertEqual(result.outputs['used_values1'],1)
        self.assertEqual(self.stack.at(stack,0,destination=tf).status,1)
        self.assertEqual(self.stack.mean(stack,weights=[0.],destination=tf).status,1)
        r.close();r.close()
        with self.assertRaises((ValueError,RuntimeError)):
            self.rotation.as_quat(r)
        def work(i):
            h=self.owner.rotation_create().outputs['handle']
            try:
                self.assertEqual(self.rotation.from_rotvec([.01*i,.2,.3],destination=h).status,0)
                return self.rotation.as_matrix(h).outputs['values']
            finally:h.close()
        with ThreadPoolExecutor(max_workers=4) as pool:
            for i,actual in enumerate(pool.map(work,range(20))):
                np.testing.assert_allclose(actual,Rotation.from_rotvec([.01*i,.2,.3]).as_matrix(),atol=3e-14, rtol=3e-13)

    def test_strict_c_cpp_ownership_and_native_failure_clients(self):
        if not shutil.which('gcc'):
            self.skipTest('GCC required')
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in GROUPS)
        def call(group,name,**changes):
            symbol='scifort_spatial_'+group+'_'+name
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            values=dict(handle='&h',destination='h',self='h',n_rotvec1='3',rotvec='rv',has_degrees='0',degrees='0',
                        status='&status',n_values1='3',n_values2='3',values='matrix',n_quat1='4',quat='zero',
                        has_scalar_first='0',scalar_first='0')
            values.update(changes)
            return symbol+'('+','.join(values[n] for n in names)+');'
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in GROUPS)+'\n'
        text+='int main(void){void *h=0;int status;double rv[3]={.2,.1,.3},zero[4]={0},matrix[9]={0};\n'
        # Factories have a different stable prefix from the method groups.
        text+='scifort_spatial_rotation_create(&h,&status);if(status||!h)return 1;\n'
        text+=call('rotation','from_rotvec')+'if(status)return 2;\n'
        text+=call('rotation','as_matrix')+'if(status||matrix[0]<.9)return 3;\n'
        text+=call('rotation','from_quat')+'if(status!=1)return 4;\n'
        text+=call('rotation','as_matrix')+'if(status||matrix[0]<.9)return 5;\n'
        text+='scifort_spatial_rotation_destroy(&h,&status);if(status||h)return 6;\n'
        text+='scifort_spatial_rotation_destroy(&h,&status);return status;}\n'
        source=self.folder/'transform_client.c';source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            exe=self.folder/(compiler+'_transform_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)

    def test_direct_native_value_and_layout_agreement(self):
        source=self.folder/'transform_reference.f90'
        source.write_text(NATIVE_REFERENCE,encoding='ascii')
        exe=self.folder/'transform_reference.exe'
        fixture.run([self.compiler,*self.flags,'-I',self.folder,source,*self.objects,'-o',exe],cwd=self.folder)
        reference=np.array(fixture.run([exe],cwd=self.folder,env=self.environment).split(),dtype=float)
        r=self.handle('rotation');tf=self.handle('rigid');other=self.handle('rigid');stack=self.handle('rigid_stack')
        self.result(self.rotation,'from_rotvec',[.2,-.1,.3],destination=r)
        q=self.result(self.rotation,'as_quat',r,canonical=True)['values']
        self.result(self.rigid,'from_components',[1.,2.,-3.],r,destination=tf)
        matrix=self.result(self.rigid,'as_matrix',tf)['values']
        self.result(self.rigid,'inverse',tf,destination=other)
        inverse=self.result(self.rigid,'as_matrix',other)['values']
        self.result(self.stack,'from_matrix',np.stack([matrix,inverse]),destination=stack)
        coords=self.result(self.stack,'as_exp_coords',stack,n_values1=2,n_values2=6)['values']
        self.result(self.stack,'mean',stack,weights=[1.,2.],destination=tf)
        mean=self.result(self.rigid,'as_matrix',tf)['values']
        np.testing.assert_allclose(np.r_[q,matrix.ravel(order='F'),coords.ravel(order='F'),mean.ravel(order='F')],
                                   reference,rtol=2e-14,atol=2e-14)


NATIVE_REFERENCE='''program direct_transform
    use scifort_kinds, only: dp
    use scifort_spatial_transform, only: rotation_type, rotation_from_rotvec
    use scifort_spatial_rigid_transform, only: rigid_transform_type, rigid_transform_stack_type, &
        rigid_from_components, rigid_stack_from_matrix
    implicit none
    type(rotation_type) :: r
    type(rigid_transform_type) :: tf, inverse
    type(rigid_transform_stack_type) :: stack
    real(dp) :: matrices(2,4,4)
    integer :: status
    r=rotation_from_rotvec([0.2_dp,-0.1_dp,0.3_dp],status=status)
    if(status/=0) stop 1
    print *,r%as_quat(canonical=.true.)
    tf=rigid_from_components([1.0_dp,2.0_dp,-3.0_dp],r,status=status)
    if(status/=0) stop 2
    print *,tf%as_matrix()
    inverse=tf%inverse()
    matrices(1,:,:)=tf%as_matrix()
    matrices(2,:,:)=inverse%as_matrix()
    stack=rigid_stack_from_matrix(matrices,status=status)
    if(status/=0) stop 3
    print *,stack%as_exp_coords()
    tf=stack%mean(weights=[1.0_dp,2.0_dp],status=status)
    if(status/=0) stop 4
    print *,tf%as_matrix()
end program direct_transform
'''
