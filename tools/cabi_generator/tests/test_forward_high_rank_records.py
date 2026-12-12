# SPDX-License-Identifier: MIT
"""Rank-fifteen record transport and literal-safe free-form folding."""
import os
import shutil
import unittest
from unittest.mock import patch
import test_optional_arrays as fixture
from test_generator import run
import audit_parser
import forward_bridges
import generate
import fortran_lines


class HighRankRecordTests(unittest.TestCase):
    setup_fixture=fixture.OptionalArrayTests.setUp
    python_outputs=fixture.OptionalArrayTests.python_outputs

    def setUp(self):
        self.setup_fixture()
        shape=','.join(':' for _ in range(15));allocation=','.join(['1']*14+['n'])
        self.native=self.root/'native.f90'
        self.native.write_text("""module original
use iso_c_binding,only:c_double
implicit none
private
public::packet,evaluate
type::packet
 complex(c_double),allocatable::values("""+shape+""")
 integer::count=0
 integer::status=2
end type
contains
recursive function evaluate(n) result(record)
 integer,intent(in)::n !! nonnegative final-axis length
 type(packet)::record
 if(n<0)return
 allocate(record%values("""+allocation+"""))
 record%values=cmplx(2,-3,c_double)
 record%count=n
 record%status=0
end function
end module
""",encoding='ascii')
        dimensions=['result_capacity'+str(i) for i in range(1,16)]
        sizes=['result_used'+str(i) for i in range(1,16)]
        docs=dict(n='nonnegative last-axis length',values='native tensor',count='native count',status='call status',
                  **{n:'used native extent' for n in sizes})
        record=dict(source='native.f90',module='original',type='packet',status='status',fields=dict(
            values=dict(argument='values',sizes=sizes,allow_unallocated=False),
            count=dict(argument='count',sizes=[],allow_unallocated=False)))
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[dict(name='evaluate',target='evaluate',shapes=dict(values=dimensions),
                description='Copy one rank-fifteen record.',argument_docs=docs,result_record=record)])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=n,minimum=0) for n in dimensions],shapes=dict(values=dimensions),
            status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,
            description='Copy a rank-fifteen result.',argument_docs=docs))
        self.config['argument_docs']={n:'output capacity' for n in dimensions}
        self.policy['array_groups']['optional']['output_dimensions']={'evaluate':{n:0 for n in dimensions}}
        self.dimensions=dimensions
        self.emit()

    def emit(self):
        for path,text in forward_bridges.artifacts(self.bridge,self.root).items():path.write_text(text,encoding='ascii')

    def test_folding_and_shared_provider_parse(self):
        lines=['  x=1 ! unchanged']
        self.assertEqual(fortran_lines.fold(lines),lines)
        line="        call consume('a,b with ''quotes''',"+','.join('argument'+str(i) for i in range(30))+')'
        folded=fortran_lines.fold([line]);self.assertTrue(all(len(n)<=132 for n in folded))
        self.assertIn("'a,b with ''quotes'''",''.join(folded))
        with self.assertRaises(ValueError):fortran_lines.fold(["        call consume('"+'long token '*40+"')"])
        with self.assertRaises(ValueError):fortran_lines.fold(['        !! @require '+'x'*150])
        with patch('audit_parser.parse',wraps=audit_parser.parse) as parser:
            self.emit();self.assertEqual(parser.call_count,1)
        self.assertTrue(all(len(n)<=132 for n in self.source.read_text().splitlines()))

    @unittest.skipUnless(shutil.which('gfortran'),'GNU Fortran required')
    def test_checked_optimized_rank_fifteen(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='ascii')
        script="""import sys,os,ctypes as C
import numpy as np
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':
 import shutil
 directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=_generated.Optional(C.CDLL(sys.argv[2]))
sizes={'result_capacity'+str(i):1 for i in range(1,16)};sizes['result_capacity15']=2
r=api.evaluate(2,**sizes);assert r.status==0 and r.outputs['count']==2
np.testing.assert_array_equal(r.outputs['values'],2-3j)
sizes['result_capacity15']=1
r=api.evaluate(2,**sizes);assert r.status==9 and r.outputs['result_used15']==2
sizes['result_capacity15']=0
r=api.evaluate(0,**sizes);assert r.status==0 and r.outputs['count']==0
sizes['result_capacity1']=0
r=api.evaluate(0,**sizes);assert r.status==9 and r.outputs['result_used1']==1
assert api.evaluate(-1,**sizes).status==2
"""
        (self.root/'rank15-check.py').write_text(script,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
            run(['python',self.root/'rank15-check.py',self.root/'python',library],folder)
