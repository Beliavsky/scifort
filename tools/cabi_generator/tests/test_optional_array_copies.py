# SPDX-License-Identifier: MIT
"""Many independent optional arrays use local allocated copies, preserving presence."""
import copy
import os
import re
import shutil
import unittest
import test_forward_records as fixture
import generate
from test_generator import run


class OptionalArrayCopyTests(unittest.TestCase):
    setup_fixture=fixture.ForwardRecordTests.setup_fixture
    emit=fixture.ForwardRecordTests.emit
    python_outputs=fixture.ForwardRecordTests.python_outputs

    def setUp(self):
        fixture.ForwardRecordTests.setUp(self)
        names=['a'+str(i) for i in range(1,11)]
        types=['real(c_double)']*6+['complex(c_double)']*2+['integer']*2
        ranks=[1,2,3,1,2,3,1,2,1,2]
        lines=['recursive function many('+','.join(names)+') result(value)']
        for n,t,r in zip(names,types,ranks):lines.append(' '+t+',optional,intent(in)::'+n+'('+','.join(':' for _ in range(r))+') !! optional coefficients')
        lines += [' type(renamed_packet)::value',' allocate(value%matrix(1,2),value%spectrum(1),value%trace(0))',
                  ' value%matrix=0',' value%spectrum=0',' value%score=0',' value%status=0']
        for i,n in enumerate(names):
            lines += [' if(present('+n+'))then','  value%score=value%score+'+str(2**i),
                '  value%matrix(1,1)=value%matrix(1,1)+size('+n+')',
                '  value%matrix(1,2)=value%matrix(1,2)+real(sum('+n+'),c_double)',' end if']
        lines += [' value%spectrum(1)=cmplx(value%matrix(1,1),value%matrix(1,2),c_double)','end function']
        self.text=fixture.NATIVE.replace('public :: evaluate,select_label','public :: evaluate,select_label,many')
        self.text=self.text.rsplit('end module',1)[0]+'\n'.join(lines)+'\nend module\n'
        self.native.write_text(self.text,encoding='ascii')
        entry=copy.deepcopy(self.bridge['entries'][0]);entry.update(name='many',target='many',copy_optional_arrays=dict(allocation_status=8))
        entry['argument_docs']={n:d for n,d in entry['argument_docs'].items() if n not in ('n','mode')}
        policy=copy.deepcopy(self.config['subroutines']['evaluate']);policy.update(symbol='example_many')
        policy.pop('optional_scalars');policy['argument_docs']={n:d for n,d in policy['argument_docs'].items() if n not in ('n','mode','has_mode')}
        policy['optional_arrays']={n:'has_'+n for n in names}
        dimensions={}
        for n,r in zip(names,ranks):
            ds=[n+'_dim'+str(i) for i in range(1,r+1)]
            entry['shapes'][n]=ds;entry['argument_docs'][n]='presence-sensitive coefficients'
            policy['shapes'][n]=ds;policy['argument_docs'].update({n:'optional coefficients','has_'+n:'zero absent; one present'})
            for d in ds:
                policy['dimensions'].append(dict(name=d,minimum=0));self.config['argument_docs'][d]='input extent';dimensions[d]=0
        self.bridge['entries'].append(entry);self.config['subroutines']['many']=policy
        self.policy['array_groups']['optional']['output_dimensions']['many']=dict(rows=1,cols=2,ns=1,nt=0)
        self.policy['array_groups']['optional'].setdefault('dimension_defaults',{})['many']=dimensions
        self.emit()

    def test_policy_and_declaration_rejections(self):
        baseline=copy.deepcopy(self.bridge)
        source=self.source.read_text();self.assertEqual(source.count('fb_result=fb_native_many'),1)
        self.assertLess(len(source),30000)
        for rule in (None,{},dict(allocation_status=0),dict(allocation_status=True),dict(allocation_status=2**31),dict(allocation_status=8,mode='copy')):
            self.bridge=copy.deepcopy(baseline);self.bridge['entries'][-1]['copy_optional_arrays']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        for text in (self.text.replace('optional,intent(in)::a1','optional,intent(inout)::a1'),
                self.text.replace('optional,intent(in)::a1','optional,target,intent(in)::a1'),
                self.text.replace('real(c_double),optional,intent(in)::a1(:)','logical,optional,intent(in)::a1(:)')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(self.text,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text();params=re.search(r'void example_many\(([^;]+)\);',header)[1]
        names=re.findall(r'\barg_(\w+)\b',params)
        def call(flag):
            mapping=dict(rows='1',cols='2',ns='1',nt='0',matrix='matrix',spectrum='spectrum',trace='&trace',score='&score',status='&status',
                rows_used='&rows',cols_used='&cols',spectrum_used='&ns',trace_used='&nt')
            for n in names:
                if n.startswith('has_a'):mapping[n]=str(flag)
                elif re.fullmatch(r'a\d+_dim\d+',n):mapping[n]='0'
                elif re.fullmatch(r'a\d+',n):mapping[n]='&integer_dummy' if int(n[1:])>=9 else '&dummy'
            return 'example_many('+','.join(mapping[n] for n in names)+');'
        client=['#include "adapter.h"','int main(void){int status,rows,cols,ns,nt,trace,integer_dummy=0;',
            'double matrix[2],spectrum[2],score,dummy=0;',call(0),'if(status||score)return 1;',
            call(1),'if(status||score!=1023||matrix[0]||matrix[1])return 2;','return 0;}']
        (self.root/'client.c').write_text('\n'.join(client)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-Werror=implicit-interface','-shared','-fPIC',
                 self.types,self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON="""import ctypes as C,os,shutil,sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]));ranks=[1,2,3,1,2,3,1,2,1,2]
def work(mask):
 kw={};size=0;total=0
 for i,rank in enumerate(ranks):
  if mask&(1<<i):
   length=0 if mask%3==0 else 2
   shape=(length,)+(1,)*(rank-1)
   kw['a'+str(i+1)]=np.full(shape,i+1,dtype=complex if i in (6,7) else int if i>=8 else float)
   size+=length;total+=length*(i+1)
 result=api.many(**kw);assert result.status==0
 assert result.outputs['score']==mask
 np.testing.assert_array_equal(result.outputs['matrix'],[[size,total]])
 np.testing.assert_array_equal(result.outputs['spectrum'],[complex(size,total)])
for mask in range(1024):work(mask)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(0,1024,7)))
"""
