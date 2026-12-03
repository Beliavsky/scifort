# SPDX-License-Identifier: MIT
"""Typed observations and independent shared vectors in generated reductions."""
import copy
import os
import shutil
import unittest
import test_reductions as fixtures
from test_generator import run
import generate
import generate_reductions
import generate_python


class TypedSharedReductionTests(fixtures.ReductionTests):
    test_metadata_signature_and_opt_in_isolation = None
    test_invalid_roles_and_names = None
    test_compiled_independent_sum_and_buffers = None

    def setUp(self):
        super().setUp()
        path = self.root/'reduction.f90'
        source = path.read_text()
        source = source.replace('(packed,extents,factor,', '(packed,extents,weights,factor,')
        source = source.replace('        !! @dimension n = size(packed)',
            '        !! @dimension w = size(weights)\n        !! @require w >= 0\n'
            '        !! @dimension n = size(packed)')
        source = source.replace('real(c_double),intent(in) :: packed', 'integer,intent(in) :: packed')
        source = source.replace('        real(c_double),intent(in) :: factor',
            '        real(c_double),intent(in) :: weights(:) !! shape (w); independent shared weights\n'
            '        real(c_double),intent(in) :: factor')
        source = source.replace('factor*sum(packed)', 'factor*sum(weights)*sum(real(packed,c_double))')
        source = source.replace('factor*packed(base+j*strides(along))',
                                'factor*sum(weights)*real(packed(base+j*strides(along)),c_double)')
        path.write_text(source, encoding='ascii')
        self.config['argument_docs'].update(w='shared vector length', weights='shared weights')
        entry = self.config['subroutines']['reduce_sum']
        entry['dimensions'].append(dict(name='w', minimum=0))
        entry['shapes']['weights'] = ['w']
        self.rule['shared_arrays'] = ['weights']

    def test_shared_metadata_and_rejections(self):
        text = self.emit()[self.root/'python/example/_generated.py']
        self.assertIn('def sum_nd(self, data, weights, factor, axis=None,', text)
        specs = self.specs(text)
        for shared in (None, [], 'weights', ['weights', 'weights'], ['packed'], ['missing'], [1]):
            rule = dict(self.rule, shared_arrays=shared)
            with self.subTest(shared=shared), self.assertRaises(ValueError):
                generate_reductions.prepare({'reduce_sum': rule}, specs,
                    self.group['defaults'], '', generate_python.py_name)
        changed = copy.deepcopy(specs)
        changed['reduce_sum']['shapes']['weights'] = ['n']
        with self.assertRaises(ValueError):
            generate_reductions.prepare({'reduce_sum': self.rule}, changed,
                self.group['defaults'], '', generate_python.py_name)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('python'), 'compiler required')
    def test_compiled_integer_shared_aliases_and_overflow(self):
        outputs = self.emit()
        outputs.update(generate.generate(self.config, self.root))
        for path, text in outputs.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding='utf-8')
        script = self.root/'check.py'
        script.write_text(SCRIPT, encoding='ascii')
        for index, flags in enumerate((['-O0', '-g', '-fcheck=all', '-fbacktrace'], ['-O3'])):
            folder = self.root/str(index)
            folder.mkdir()
            library = folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran', *flags, '-std=f2018', '-shared', '-fPIC',
                 self.root/'reduction.f90', self.root/'adapter.f90', '-o', library], folder)
            run(['python', script, self.root/'python', library], folder)


SCRIPT = '''import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Tensors
api=Tensors(C.CDLL(sys.argv[2]))
weights=np.array([.25,.75])
for shape in ((3,),(2,3),(2,1,3),(0,3),(2,0,3)):
 x=np.arange(np.prod(shape),dtype=np.intc).reshape(shape)
 for data in (x,np.asfortranarray(x),x[::-1],x.astype('>i4')):
  for axis in (None,*range(x.ndim),-1):
   for keep in (False,True):
    expected=2*np.sum(data,axis=axis,keepdims=keep,dtype=float)+.5
    result=api.sum_nd(data,weights,2.,axis=axis,keepdims=keep,bias=.5)
    assert result.status==0
    np.testing.assert_array_equal(result.outputs['totals'],expected)
maximum=np.iinfo(np.intc).max
np.testing.assert_equal(api.sum_nd(np.array([maximum],dtype='i8'),weights,1.).outputs['totals'],maximum)
for x in ([1.],[True],np.array([maximum+1],dtype='i8'),np.array([2**64-1],dtype='u8')):
 try:api.sum_nd(x,weights,1.)
 except (TypeError,ValueError):pass
 else:raise AssertionError('integer conversion accepted invalid input')
for weights in ([[1.]],['x'],[True]):
 try:api.sum_nd(np.array([1],dtype=np.intc),weights,1.)
 except (TypeError,ValueError):pass
 else:raise AssertionError('invalid shared vector')
x=np.arange(6,dtype=np.intc).reshape(2,3)
np.testing.assert_equal(api.sum_nd(x,[],1.).outputs['totals'],0.)
weights=np.array([.25,.75])
try:api.sum_nd(x,weights,1.,axis=1,out=weights)
except ValueError:pass
else:raise AssertionError('output/shared alias hidden')
# Read-only input aliases are copied into disjoint buffers before C.
shared=x.view(np.float64).reshape(-1) if x.shape[-1]%2==0 else x.ravel()[:2]
result=api.sum_nd(x,shared,1.)
np.testing.assert_equal(result.outputs['totals'],float(x.sum())*float(shared.sum()))
'''
