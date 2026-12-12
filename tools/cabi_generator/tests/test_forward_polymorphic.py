# SPDX-License-Identifier: MIT
"""Reviewed numeric class(*) inputs retain Fortran-only dynamic descriptors."""
import copy
import os
import re
import shutil
import unittest
import test_optional_arrays as fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
        'type::box','real(c_double)::value','end type','public::matrix,scalar,tensor','contains']
    for target,rank in (('matrix',2),('scalar',0),('tensor',15)):
        names=('a','b','c','d') if rank==2 else ('x',)
        lines+=['recursive subroutine '+target+'('+','.join((*names,'values','status'))+')']
        shape='('+','.join(':' for _ in range(rank))+')' if rank else ''
        for n in names:lines+=['class(*),intent(in)'+(',optional' if rank in (0,2) else '')+'::'+n+shape+' !! numeric input']
        lines+=['complex(c_double),intent(out)::values(:) !! two result entries',
            'integer,intent(out)::status !! call status','complex(c_double)::v','integer::k',
            'status=1','if(size(values)/=2)return','values=0','status=0']
        for index,name in enumerate(names):
            if rank in (0,2):lines+=['if(present('+name+'))then']
            lines+=['select type('+name+')']
            value='sum('+name+')' if rank else name
            for code,cat in enumerate(('real(c_double)','complex(c_double)','integer'),1):
                lines+=['type is('+cat+')','v='+value,'k='+str(code)]
            lines+=['class default','status=3','return','end select',
                'values(1)=values(1)+v',
                'values(2)=values(2)+cmplx(real(k,c_double),'+str(2**index)+'.0_c_double,c_double)']
            if rank in (0,2):lines+=['end if']
        lines+=['end subroutine '+target]
    return '\n'.join(lines+['end module',''])


class PolymorphicInputTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output='optional.f90')
        self.config['argument_docs']={};self.config['subroutines']={}
        self.policy['array_groups']['optional'].update(output_dimensions={},dimension_defaults={})
        for target,rank in (('matrix',2),('scalar',0),('tensor',15)):
            for category in ('real','complex','integer'):
                name=target+'_'+category;names=('a','b','c','d') if rank==2 else ('x',)
                shapes={n:['n_'+n+str(i+1) for i in range(rank)] for n in names if rank}
                shapes['values']=['p'];docs={n:'numeric input' for n in names}
                docs.update(values='result entries',status='call status')
                self.bridge['entries'].append(dict(name=name,target=target,description='Inspect concrete numeric inputs.',
                    shapes=shapes,argument_docs=docs,polymorphic_inputs={n:category for n in names}))
                dims=[d for ds in shapes.values() for d in ds]
                opts=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in dims],
                    shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                    description='Inspect numeric class inputs.',argument_docs=dict(docs))
                if rank==2:
                    opts['optional_arrays']={n:'has_'+n for n in names}
                    opts['argument_docs'].update({'has_'+n:'presence flag' for n in names})
                    self.policy['array_groups']['optional']['dimension_defaults'][name]={d:0 for d in dims if d!='p'}
                if rank==0:
                    opts['optional_scalars']={'x':'has_x'}
                    opts['argument_docs']['has_x']='presence flag'
                self.config['subroutines'][name]=opts
                self.config['argument_docs'].update({d:'buffer extent' for d in dims})
                self.policy['array_groups']['optional']['output_dimensions'][name]=dict(p=2)

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for path,text in outputs.items():path.write_text(text,encoding='ascii')
        return outputs

    def test_declarations_and_rejections(self):
        import forward_polymorphic
        args=[dict(name='x',type='class(*)',attributes=['intent(in)'],rank=0,shape=None)]
        saved=copy.deepcopy(args)
        specialized=forward_polymorphic.prepare(dict(polymorphic_inputs=dict(x='real')),args,'c_double')
        self.assertEqual(args,saved)
        self.assertEqual(specialized[0]['type'],'real(c_double)')
        self.assertIs(forward_polymorphic.prepare({},args,'c_double'),args)
        with self.assertRaises(ValueError):
            forward_polymorphic.prepare(dict(polymorphic_inputs=dict(x='real')),
                [dict(args[0],attributes=['intent(in)','contiguous'])],'c_double')
        output=self.emit()[self.source]
        self.assertEqual(self.emit()[self.source],output)
        self.assertNotIn('class(*)',output)
        self.assertIn('real(c_double), intent(in), optional :: a(:,:)',output)
        self.assertIn('complex(c_double), intent(in), optional :: a(:,:)',output)
        self.assertIn('integer, intent(in), optional :: a(:,:)',output)
        baseline=copy.deepcopy(self.bridge)
        for mapping in (None,{},[],dict(unknown='real'),dict(values='complex'),dict(a='logical'),dict(a=1)):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['polymorphic_inputs']=mapping
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;source=provider()
        for altered in (source.replace('class(*),intent(in),optional::a','class(*),intent(out),optional::a'),
            source.replace('class(*),intent(in),optional::a','class(*),intent(in),optional,pointer::a'),
            source.replace('class(*),intent(in),optional::a','class(*),intent(in),optional,allocatable::a'),
            source.replace('class(*),intent(in),optional::a','class(*),intent(in),optional,target::a'),
            source.replace('::a(:,:)','::a(2,2)'),source.replace('::a(:,:)','::a(..)'),
            source.replace('class(*),intent(in),optional::a','class(box),intent(in),optional::a'),
            source.replace('class(*),intent(in),optional::a','real(c_double),intent(in),optional::a')):
            self.native.write_text(altered,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(source,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc') and shutil.which('python'),'compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text();lines=['#include "adapter.h"',
            'int main(void){double real_data[1]={3},complex_data[2]={3,4},dummy[1]={0},values[4];',
            'int integer_data[1]={3},status;']
        for category,code in (('real',1),('complex',2),('integer',3)):
            symbol='example_matrix_'+category
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1]
            names=re.findall(r'\barg_(\w+)\b',params)
            mapping={n:'0' for n in names};mapping.update(p='2',status='&status',values='values')
            for n in ('a','b','c','d'):mapping[n]='integer_data' if category=='integer' else 'dummy'
            def call():return symbol+'('+','.join(mapping[n] for n in names)+');'
            lines+=[call(),'if(status||values[0]||values[1]||values[2]||values[3])return 1;']
            mapping.update(n_a1='1',n_a2='1',has_a='1',a=category+'_data')
            lines+=[call(),'if(status||values[0]!=3||values[1]!='+('4' if category=='complex' else '0')+
                '||values[2]!='+str(code)+'||values[3]!=1)return 2;']
        lines+=['return 0;}'];client=self.root/'client.c';client.write_text('\n'.join(lines)+'\n')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,client,library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
import numpy as np
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':handle=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
for cat,code,dtype in [('real',1,float),('complex',2,complex),('integer',3,np.intc)]:
 method=getattr(api,'matrix_'+cat)
 data=np.array([[1,2],[3,4]],dtype=dtype)
 if cat=='complex':data+=.5j*data
 data.flags.writeable=False
 for mask in range(16):
  kw={n:data.copy() if mask&(1<<i) else None for i,n in enumerate('abcd')}
  r=method(**kw);assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],[sum(mask&(1<<i)!=0 for i in range(4))*data.sum(),complex(code*mask.bit_count(),mask)])
 for n in 'abcd':
  r=method(**{n:np.empty((0,2),dtype=dtype)});assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],[0,complex(code,1<<'abcd'.index(n))])
 for target,shape in [('scalar',()),('tensor',(1,)*14+(2,))]:
  value=np.full(shape,2,dtype=dtype)
  if cat=='complex':value=value+3j
  r=getattr(api,target+'_'+cat)(value);assert r.status==0
  np.testing.assert_array_equal(r.outputs['values'],[value.sum(),complex(code,1)])
 r=getattr(api,'scalar_'+cat)();assert r.status==0
 np.testing.assert_array_equal(r.outputs['values'],[0,0])
 gate=Barrier(4,timeout=60)
 def work(_):
  for repeat in range(8):
   gate.wait();r=method(a=data,d=data.copy())
   assert r.status==0
   np.testing.assert_array_equal(r.outputs['values'],[2*data.sum(),complex(2*code,9)])
 with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
 out=np.full(2,99+1j,dtype=complex)
 r=method(a=data,out=dict(values=out));assert r.status==0
 assert r.outputs['values'] is out
 r=method(a=data,p=1);assert r.status==1
'''
