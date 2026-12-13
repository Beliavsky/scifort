# SPDX-License-Identifier: MIT
"""Per-element enum decoding preserves optional string-vector presence."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

CHOICES={'reflect':-2147483648,"don't":7,'near':19}


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private',
           'public::required,optional_input,ranked,function_input','contains']
    for name in ('required','optional_input','ranked','function_input'):
        function=name=='function_input';optional=name!='required'
        lines += [('function '+name+'(x,modes,status) result(value)' if function else
                   'subroutine '+name+'(x,modes,value,status)'),
            'real(c_double),intent(in)::x('+('..' if name=='ranked' else ':')+')',
            'character(len='+('9' if name=='required' else '*')+'),intent(in)'+
                (',optional' if optional else '')+'::modes(:)',
            'real(c_double)'+('' if function else ',intent(out)')+'::value',
            'integer,intent(out)::status','integer::i','value=100+size(x)']
        if optional:lines+=['if(present(modes))then']
        lines+=['value=200+size(x)','do i=1,size(modes)',
                'value=value+i*len_trim(modes(i))','end do']
        if optional:lines+=['end if']
        lines+=['status=0','end '+('function' if function else 'subroutine')]
    return '\n'.join(lines+['end module',''])


class CharacterArrayTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={}
        self.config['argument_docs']={d:'buffer extent' for d in ('nx','nm','r')}
        for name in ('required','optional_input','ranked','function_input'):
            shapes=dict(x=['nx'],modes=['nm'])
            docs=dict(x='input image',modes='per-element enum codes',value='presence-sensitive summary',status='completion')
            entry=dict(name=name,target=name,shapes=shapes,argument_docs=docs,
                description='Decode a reviewed string vector.',
                character_array_inputs=dict(modes=dict(choices=CHOICES,allocation_status=8)))
            if name=='function_input':entry['result_argument']='value'
            if name=='ranked':
                shapes['x_shape']=['r'];docs['x_shape']='native image extents'
                entry['rank_dispatch']=dict(arrays=dict(x='x_shape'),minimum_rank=1,maximum_rank=15)
            self.bridge['entries'].append(entry)
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in ('nx','nm')],
                shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,
                description=entry['description'],argument_docs=dict(docs))
            if name!='required':
                policy['optional_arrays']=dict(modes='has_modes')
                policy['argument_docs']['has_modes']='zero absent; one present'
            if name=='ranked':
                policy['dimensions'].append(dict(name='r',minimum=0))
                policy['native_array_attributes']=dict(x=['contiguous','target'])
            self.config['subroutines'][name]=policy
        self.policy['array_groups']['optional']['dimension_defaults']={n:dict(nm=0)
            for n in ('optional_input','ranked','function_input')}

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t)
        return outputs

    def test_choices_shapes_and_rejections(self):
        self.assertEqual(self.emit(),self.emit())
        original=copy.deepcopy(self.bridge)
        for value in (None,{},dict(missing=dict(choices=CHOICES,allocation_status=8)),
                      dict(modes=dict(choices={},allocation_status=8)),
                      dict(modes=dict(choices={'a':1,'b':1},allocation_status=8)),
                      dict(modes=dict(choices={'a ':1},allocation_status=8)),
                      dict(modes=dict(choices={'a\n':1},allocation_status=8)),
                      dict(modes=dict(choices={'a':True},allocation_status=8)),
                      dict(modes=dict(choices={'a':2**31},allocation_status=8)),
                      dict(modes=dict(choices=CHOICES,allocation_status=0))):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['character_array_inputs']=value
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        for before,after in (('modes(:)','modes(:,:)'),('modes(:)','modes(0:)'),
                             ('intent(in)::modes','intent(out)::modes'),
                             ('character(len=*)','character(len=3)')):
            self.native.write_text(provider().replace(before,after))
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(provider().replace('character(len=*)','character(len=9)'))
        self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        calls=[]
        for name in ('required','optional_input','ranked','function_input'):
            symbol='example_'+name
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
            vals=dict(nx='3',nm='3',r='1',x_shape='shape',x='x',modes='modes',has_modes='1',value='&value',status='&status')
            calls += [symbol+'('+','.join(vals[n] for n in params)+');',
                      'if(status || value!=232)return 1;',
                      'modes[1]=31;value=73;',symbol+'('+','.join(vals[n] for n in params)+');',
                      'if(status!=9 || value!=73)return 2;']
            if name!='required':
                absent=dict(vals,has_modes='0')
                calls += [symbol+'('+','.join(absent[n] for n in params)+');',
                          'if(status || value!=103)return 3;']
            calls+=['modes[1]=7;']
        (self.root/'client.c').write_text('#include "adapter.h"\n#include <limits.h>\n'
            'int main(void){int status,shape[1]={3},modes[3]={INT_MIN,7,19};'
            'double x[3]={1,2,3},value;\n'+'\n'.join(calls)+'\nreturn 0;}\n')
        (self.root/'check.py').write_text(PYTHON)
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


PYTHON='''import ctypes as C,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
codes=np.array([-2147483648,7,19],dtype=np.intc)
for name in ('required','optional_input','ranked','function_input'):
 f=getattr(api,name)
 def call(modes):return f([3],[1.,2.,3.],modes=modes) if name=='ranked' else f([1.,2.,3.],modes=modes)
 assert call(codes).outputs['value']==232
 assert call(codes[::-1]).outputs['value']==238
 assert call(np.array([],dtype=np.intc)).outputs['value']==203
 if name!='required':assert call(None).outputs['value']==103
 result=call([31])
 assert result.status==9
for rank in range(1,16):
 shape=np.ones(rank,dtype=np.intc);shape[0]=3
 for modes in (None,codes,codes[:0]):
  r=api.ranked(shape,[1.,2.,3.],modes=modes)
  assert r.status==0
  assert r.outputs['value']==(103 if modes is None else 232 if modes.size else 203)
with ThreadPoolExecutor(max_workers=4) as pool:
 for i,r in enumerate(pool.map(lambda i:api.ranked([3],[1.,2.,3.],modes=None if i%2 else codes),range(30))):
  assert r.status==0 and r.outputs['value']==(103 if i%2 else 232)
'''

del _Fixture

if __name__=='__main__':unittest.main()
