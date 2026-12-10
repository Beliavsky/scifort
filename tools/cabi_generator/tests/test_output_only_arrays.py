# SPDX-License-Identifier: MIT
"""Output-only procedures accept caller-selected dimensions without scalar inputs."""
import shutil
import unittest
import test_python_arrays as fixture
from test_generator import run
import generate

SOURCE = """module example_arrays
use iso_c_binding, only: c_double
implicit none
private
public :: grid
contains
subroutine grid(y,status)
 !! @dimension rows = size(y,1)
 !! @dimension cols = size(y,2)
 !! @require rows >= 0
 !! @require cols >= 0
 real(c_double), intent(out) :: y(:,:) !! shape (rows,cols); fixture values
 integer, intent(out) :: status !! zero on success
 integer :: i,j
 do j=1,size(y,2)
  do i=1,size(y,1)
   y(i,j)=i+10*j
  end do
 end do
 status=0
end subroutine
end module
"""


class OutputOnlyArrayTests(fixture.PythonArrayGeneratorTests):
    test_generic_group_signatures_and_metadata=None
    test_missing_contract_bad_defaults_and_dimension_sources=None
    test_group_collisions_and_invalid_shapes_of_policy=None
    test_pipeline_build_and_coverage_include_array_groups=None

    def setUp(self):
        super().setUp()
        (self.root/'array_ops.f90').write_text(SOURCE,encoding='ascii')
        self.array['subroutines']=dict(grid=dict(symbol='example_grid',
            dimensions=[dict(name='rows',minimum=0),dict(name='cols',minimum=0)],
            shapes=dict(y=['rows','cols']),status_argument='status',invalid_status=1,
            description='Fill a caller-owned grid.',shape_contract=True))
        self.array['argument_docs'].update(rows='row count',cols='column count',y='fixture output')
        self.policy['array_groups']['matrices']['defaults']={}
        self.policy['array_groups']['matrices']['output_dimensions']=dict(grid=dict(rows=2,cols=3))

    def test_output_only_python_syntax_and_signature(self):
        outputs=self.generate()
        text=outputs[self.root/'python/example/_generated.py']
        compile(text,'<output-only generated>','exec')
        self.assertIn('def grid(self, *, rows=2, cols=3, out=None):',text)
        self.assertNotIn('scifort',text.lower())

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('python'),'compiler/Python required')
    def test_output_only_checked_optimized_runtime(self):
        outputs=self.generate();outputs.update(generate.generate(self.array,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        script=self.root/'check.py'
        script.write_text("""import ctypes as C
import sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Matrices
api=Matrices(C.CDLL(sys.argv[2]))
for rows,cols in ((2,3),(0,3),(3,0),(1,1),(4,2)):
 out=np.full((rows,cols),-99.,order='F')
 result=api.grid(rows=rows,cols=cols,out={'y':out})
 assert result.status==0
 expected=np.arange(1,rows+1)[:,None]+10*np.arange(1,cols+1)[None,:]
 np.testing.assert_array_equal(out,expected)
 if out.size:assert np.shares_memory(out,result.outputs['y'])
assert api.grid().outputs['y'].shape==(2,3)
for rows in (True,1.5,-1,2**31):
 try:api.grid(rows=rows)
 except (TypeError,ValueError):pass
 else:raise AssertionError(rows)
""",encoding='ascii')
        for index,flags in enumerate((['-O0','-g','-fcheck=all','-fbacktrace'],['-O3'])):
            folder=self.root/str(index);folder.mkdir()
            library=folder/('example.dll' if __import__('os').name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.root/'array_ops.f90',self.root/'array_api.f90','-o',library],folder)
            run(['python',script,self.root/'python',library],folder)
