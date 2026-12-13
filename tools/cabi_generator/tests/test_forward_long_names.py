# SPDX-License-Identifier: MIT
"""Long public names keep bounded, deterministic, collision-checked private aliases."""
import os
import re
import shutil
import unittest
from unittest.mock import patch
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate

NAMES=['fn_'+'a'*50,'fn_'+'a'*51,'fn_'+'a'*59+'1','fn_'+'a'*59+'2']


class LongNameTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90'
        lines=['module original','use iso_c_binding,only:c_double','implicit none','private']
        lines+=['public::'+n for n in NAMES];lines+=['contains']
        for i,name in enumerate(NAMES):
            lines+=['recursive function '+name+'(x) result(y)',
                'real(c_double),intent(in)::x(:)','real(c_double),allocatable::y(:)',
                'y='+str(i+1)+'*x','end function '+name]
        self.native.write_text('\n'.join(lines+['end module'])+'\n')
        docs=dict(x='input',value='scaled result',status='completion')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[dict(name='case'+str(i),target=n,description='Call a long native name.',
                shapes=dict(x=['nx'],value=['ny']),argument_docs=docs,result_argument='value') for i,n in enumerate(NAMES)])
        self.config['subroutines']={'case'+str(i):dict(symbol='example_case'+str(i),
            dimensions=[dict(name=d,minimum=0) for d in ('nx','ny')],shapes=dict(x=['nx'],value=['ny']),
            status_argument='status',invalid_status=9,description='Call a long native name.',
            recursive_adapter=True,shape_contract=True,argument_docs=docs) for i in range(len(NAMES))}
        self.config['argument_docs']=dict(nx='input extent',ny='output extent')
        self.policy['array_groups']['optional']['output_dimensions']={'case'+str(i):dict(ny=0) for i in range(len(NAMES))}
        self.emit()

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t)
        return output

    def test_determinism_boundary_and_collision_rejection(self):
        self.assertEqual(self.emit(),self.emit());generate.generate(self.config,self.root)
        aliases=[forward_bridges.native_alias(n) for n in NAMES]
        self.assertEqual(aliases[0],'fb_native_'+NAMES[0])
        self.assertEqual(len(set(aliases)),len(NAMES))
        for alias in aliases:self.assertLessEqual(len(alias),63)
        for text in self.emit().values():self.assertLessEqual(max(map(len,text.splitlines())),132)
        with patch.object(forward_bridges,'native_alias',return_value='fb_collision'):
            with self.assertRaisesRegex(ValueError,'aliases collide'):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        calls=[]
        for i in range(len(NAMES)):
            params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_case'+str(i)+r'\(([^;]+)\);',output[self.root/'adapter.h'])[1])
            values=dict(nx='2',ny='2',x='x',value='value',status='&status')
            calls+=['example_case'+str(i)+'('+','.join(values[n] for n in params)+');',
                    'if(status || value[0]!='+str(3*(i+1))+' || value[1]!='+str(4*(i+1))+')return '+str(i+1)+';']
        (self.root/'client.c').write_text('#include "adapter.h"\nint main(void){int status;double x[2]={3,4},value[2];\n'+
            '\n'.join(calls)+'\nreturn 0;\n}\n')
        (self.root/'check.py').write_text('''import ctypes as C,sys
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for i in range(4):
 r=getattr(api,'case'+str(i))([3.,4.],ny=2)
 assert r.status==0 and r.outputs['value'].tolist()==[3*(i+1),4*(i+1)]
''')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if shutil.which(compiler):
                    exe=folder/(compiler+'.exe')
                    run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                         '-I',self.root,self.root/'client.c',library,'-o',exe],folder)
                    run([exe],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)


if __name__=='__main__':unittest.main()
