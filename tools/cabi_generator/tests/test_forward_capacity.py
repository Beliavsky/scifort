# SPDX-License-Identifier: MIT
"""Independent caller-capacity allocated-argument forwarding tests."""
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
           'public :: make_real,make_complex','contains']
    for cat in ('real','complex'):
        lines+=['recursive subroutine make_'+cat+'(x,values,times,mode,status,weights)',
            cat+'(c_double),intent(in)::x(:) !! observations',
            cat+'(c_double),allocatable,intent(out)::values(:,:) !! two output columns',
            'real(c_double),allocatable,optional,intent(out)::times(:) !! optional coordinate grid',
            'integer,intent(in)::mode !! fixture failure mode',
            'integer,intent(out)::status !! call status',
            'real(c_double),optional,intent(in)::weights(:) !! optional coefficient input',
            'integer::i','status=3','if(mode==1)return','status=0',
            'if(mode/=2)then','allocate(values(size(x),2))','values(:,1)=x','values(:,2)=2*x',
            'if(present(weights))values=values+100+sum(weights)','end if',
            'if(present(times).and.mode/=3)then','allocate(times(size(x)))',
            'times=[(real(i-1,c_double),i=1,size(x))]','end if','end subroutine']
    return '\n'.join(lines+['end module',''])


class ForwardCapacityTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={n:'extent' for n in ('n','nw','p','q','t')}
        self.policy['array_groups']['optional']['output_dimensions']={}
        self.policy['array_groups']['optional']['dimension_defaults']={}
        for cat in ('real','complex'):
            name='make_'+cat;shapes=dict(x=['n'],weights=['nw'],values=['p','q'],times=['t'])
            docs=dict(x='observations',values='caller-capacity columns',times='caller-capacity grid',
                mode='failure injection',status='call status',weights='optional coefficients',
                used_rows='used row count',used_columns='used column count',used_times='used time count')
            self.bridge['entries'].append(dict(name=name,target=name,description='Copy allocated native output arguments.',
                shapes=shapes,argument_docs=docs,output_capacity=dict(
                    values=dict(sizes=['used_rows','used_columns'],allow_unallocated=False),
                    times=dict(sizes=['used_times'],allow_unallocated=False))))
            self.config['subroutines'][name]=dict(symbol='example_'+name,
                dimensions=[dict(name=n,minimum=0) for n in ('n','nw','p','q','t')],shapes=shapes,
                status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Copy allocated outputs.',optional_arrays=dict(weights='has_weights'),
                argument_docs=dict(docs,has_weights='presence flag'))
            self.policy['array_groups']['optional']['output_dimensions'][name]=dict(p=0,q=0,t=0)
            self.policy['array_groups']['optional']['dimension_defaults'][name]=dict(nw=0)
        self.emit()

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t,encoding='ascii')
        return outputs

    def test_contracts_and_rejections(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for policy in (None,[],{},dict(x=dict(sizes=['used'],allow_unallocated=False)),
            dict(values=dict(sizes=[],allow_unallocated=False)),
            dict(values=dict(sizes=['p','q'],allow_unallocated=False)),
            dict(values=dict(sizes=['used','used'],allow_unallocated=False)),
            dict(values=dict(sizes=['a','b'],allow_unallocated=1))):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][0]['output_capacity']=policy
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline;self.emit()
        self.bridge['entries'][0]['name']='values'
        with self.assertRaises(ValueError):self.emit()
        self.bridge['entries'][0]['name']='make_real'
        self.bridge['entries'][0]['allocatable_outputs']=['values']
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        optional=copy.deepcopy(self.bridge['entries'][0]);optional['name']='optional_grid'
        optional['output_capacity']['times']['allow_unallocated']=True
        self.bridge['entries'].append(optional)
        policy=copy.deepcopy(self.config['subroutines']['make_real'])
        policy['symbol']='example_optional_grid';self.config['subroutines']['optional_grid']=policy
        self.policy['array_groups']['optional']['output_dimensions']['optional_grid']=dict(p=0,q=0,t=0)
        self.policy['array_groups']['optional']['dimension_defaults']['optional_grid']=dict(nw=0)
        self.emit()
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        lines=['#include "adapter.h"','int main(void){',
            'double x[6]={1,.25,2,-.5,3,.75},values[24],times[4],weights[1]={0};',
            'int rows,columns,used_times,status;']
        header=(self.root/'adapter.h').read_text()
        for cat in ('real','complex'):
            symbol='example_make_'+cat
            parameters=re.search(r'void '+symbol+r'\(([^;]+)\);',header).group(1)
            names=re.findall(r'\barg_(\w+)\b',parameters)
            mapping=dict(n='3',nw='0',p='4',q='3',t='4',x='x',values='values',times='times',
                weights='weights',has_weights='0',mode='0',used_rows='&rows',used_columns='&columns',
                used_times='&used_times',status='&status')
            def call():return symbol+'('+','.join(mapping[n] for n in names)+');'
            lines+=[call(),'if(status||rows!=3||columns!=2||used_times!=3)return 1;',
                'if(values[0]!=1||times[2]!=2||times[3]!=0)return 2;']
            mapping['p']='2'
            error_value='99' if cat=='complex' else '0'
            lines+=['values[0]=99;',call(),'if(status!=9||rows!=3||columns!=2||used_times!=3||values[0]!='+error_value+')return 3;']
            mapping['p']='4';mapping['mode']='1'
            lines+=['values[0]=99;',call(),'if(status!=3||rows||columns||used_times||values[0]!='+error_value+')return 4;']
        lines+=['return 0;}'];(self.root/'client.c').write_text('\n'.join(lines)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON='''import os,sys,ctypes as C
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 handle=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
for cat in ('real','complex'):
 method=getattr(api,'make_'+cat)
 x=np.array([1.,2.,3.]) if cat=='real' else np.array([1.+.25j,2.-.5j,3.+.75j])
 result=method(x,0,p=4,q=3,t=4)
 assert result.status==0
 np.testing.assert_array_equal(result.outputs['values'][:3,:2],np.column_stack((x,2*x)))
 np.testing.assert_array_equal(result.outputs['values'][3,:],0)
 np.testing.assert_array_equal(result.outputs['values'][:,2],0)
 for p,q,t in ((2,2,3),(3,1,3),(3,2,2)):
  out=np.full((p,q),99,dtype=complex if cat=='complex' else float,order='F')
  result=method(x,0,p=p,q=q,t=t,out=dict(values=out))
  assert result.status==9
  assert tuple(result.outputs[n] for n in ('used_rows','used_columns','used_times'))==(3,2,3)
  np.testing.assert_array_equal(result.outputs['values'],99 if cat=='complex' else 0)
 for mode in (1,2,3):
  out=np.full((3,2),99,dtype=complex if cat=='complex' else float,order='F')
  result=method(x,mode,p=3,q=2,t=3,out=dict(values=out))
  assert result.status==(3 if mode==1 else 9)
  np.testing.assert_array_equal(result.outputs['values'],99 if cat=='complex' else 0)
 result=method(x,0,weights=[],p=3,q=2,t=3)
 np.testing.assert_array_equal(result.outputs['values'],np.column_stack((x,2*x))+100)
 result=method(x[:0],0,p=0,q=2,t=0)
 assert result.status==0 and result.outputs['used_columns']==2
 def work(i):
  result=method(x,0,p=3,q=2,t=3)
  assert result.status==0
  np.testing.assert_array_equal(result.outputs['values'],np.column_stack((x,2*x)))
 with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(16)))
r=api.optional_grid([1.,2.],3,p=2,q=2,t=2)
assert r.status==0 and r.outputs['used_times']==0
np.testing.assert_array_equal(r.outputs['times'],0)
np.testing.assert_array_equal(r.outputs['values'],[[1,2],[2,4]])
'''
