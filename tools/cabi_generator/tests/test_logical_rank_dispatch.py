# SPDX-License-Identifier: MIT
"""Portable Fortran logical rank remapping and integer C output transport."""
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
        'public :: evaluate','abstract interface','pure logical function compare(a,b)',
        'import c_double','real(c_double),intent(in)::a,b','end function','end interface','contains',
        'recursive subroutine evaluate(x,mask,func,status)',
        'real(c_double),intent(in)::x(..)','logical,intent(inout)::mask(..)',
        'procedure(compare)::func','integer,intent(out)::status',
        'real(c_double),allocatable::values(:)','logical,allocatable::flags(:)','integer::i',
        'status=1','if(rank(x)/=rank(mask))return','if(any(shape(x)/=shape(mask)))return',
        'select rank(x)']
    for rank in range(16):
        lines+=['rank('+str(rank)+')', 'values=[x]' if rank==0 else 'values=reshape(x,[size(x)])']
    lines+=['end select','allocate(flags(size(values)))','do i=1,size(values)',
            'flags(i)=func(values(i),0.0_c_double)','end do','select rank(mask)']
    for rank in range(16):
        lines+=['rank('+str(rank)+')','mask=flags(1)' if rank==0 else 'mask=reshape(flags,shape(mask))']
    return '\n'.join(lines+['end select','status=0','end subroutine','end module',''])


class LogicalRankDispatchTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        shapes=dict(x_shape=['r'],mask_shape=['r'],x=['nx'],mask=['nm'])
        docs=dict(x_shape='input extents',mask_shape='output extents',x='input values',
                  mask='logical output flags',func='pure comparison',status='completion')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(
                name='evaluate',target='evaluate',description='Evaluate a logical mask.',
                shapes=shapes,argument_docs=docs,
                rank_dispatch=dict(arrays=dict(x='x_shape',mask='mask_shape'),minimum_rank=0,maximum_rank=15),
                initialize_inout=dict(mask='fresh output buffer; the native procedure overwrites every element'),
                callback_adapters=dict(func=dict(source='native.f90',module='original',interface='compare',
                    mode='pure_predicate',scalar_count=2,lifetime='call')))])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=n,minimum=0) for n in ('r','nx','nm')],shapes=shapes,
            status_argument='status',invalid_status=9,description='Evaluate a logical mask.',
            shape_contract=True,recursive_adapter=True,output_error_status=8,
            native_array_attributes=dict(x=['contiguous','target'],mask=['contiguous','target']),
            logical_outputs=dict(mask={'false':0,'true':1}),
            callbacks=dict(func=dict(interface='fb_pure_predicate_2',signature='pure_reals_to_real',
                arity=2,context='context')),argument_docs=dict(docs,context='read-only context')))
        self.config['argument_docs']={n:'extent' for n in ('r','nx','nm')}
        self.policy['array_groups']['optional']['output_dimensions']=dict(evaluate={'nm':0})
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_remapping_and_invalid_input_protocol(self):
        text=self.source.read_text()
        self.assertNotIn('fb_address_mask',text)
        self.assertIn('fb_mask_2(1:mask_shape(1),1:mask_shape(2)) => mask',text)
        original=provider()
        self.native.write_text(original.replace('logical,intent(inout)::mask(..)',
                                                'logical,intent(in)::mask(..)'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_evaluate\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
        values=dict(r='1',nx='3',nm='3',x_shape='shape',mask_shape='outshape',x='x',mask='mask',
                    func='compare',context='0',status='&status')
        call='example_evaluate('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
static double compare(double a,double b,void*p){(void)p;return a>b?1:0;}
int main(void){int status=0,shape[1]={3},outshape[1]={3},mask[3]={7,7,7};double x[3]={-1,0,1};
'''+call+'''
return status || mask[0]!=0 || mask[1]!=0 || mask[2]!=1;}
''',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for rank in range(16):
 for empty in (False,True):
  if rank==0 and empty:continue
  shape=[1]*rank
  if rank:shape[0]=0 if empty else 3
  x=np.array([1.]) if rank==0 else np.linspace(-1,1,int(np.prod(shape)))
  dims=np.array(shape,np.intc)
  r=api.evaluate(dims,dims.copy(),x,lambda a,b:a>b,nm=x.size)
  assert r.status==0,(rank,empty,r)
  np.testing.assert_array_equal(r.outputs['mask'],x>0)
assert api.evaluate([3],[2],[-1.,0.,1.],lambda a,b:a>b,nm=2).status==1
assert api.evaluate([3],[3],[-1.,0.],lambda a,b:a>b,nm=3).status==9
marker=RuntimeError('identity')
def fail(a,b):raise marker
out=np.full(3,7,dtype=np.intc)
try:api.evaluate([3],[3],[-1.,0.,1.],fail,nm=3,out={'mask':out})
except RuntimeError as e:assert e is marker
else:raise AssertionError('lost exception')
np.testing.assert_array_equal(out,7)
'''


if __name__=='__main__':unittest.main()
