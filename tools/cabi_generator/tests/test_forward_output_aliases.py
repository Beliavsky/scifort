# SPDX-License-Identifier: MIT
"""Output aliases prevent array/intrinsic ambiguity in allocated capacities."""
import copy,os,re,shutil,unittest
import forward_bridges,generate
import test_optional_arrays as fixture
from test_generator import run

SOURCE='''module original
implicit none
private
public::form
contains
recursive subroutine form(n,shape,status)
 integer,intent(in)::n !! requested vector length
 integer,allocatable,intent(out)::shape(:) !! returned extents
 integer,intent(out)::status !! completion
 integer::i
 status=1
 if(n<0)return
 shape=[(i,i=1,n)]
 status=0
end subroutine
end module
'''

class OutputAliasTests(unittest.TestCase):
 setup_fixture=fixture.OptionalArrayTests.setUp
 python_outputs=fixture.OptionalArrayTests.python_outputs
 def setUp(self):
  self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(SOURCE,encoding='ascii')
  docs=dict(n='requested count',grid_shape='copied extents',used='required count',status='completion')
  self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,output='optional.f90',entries=[dict(name='form',target='form',argument_names=dict(shape='grid_shape'),shapes=dict(grid_shape=['cap']),argument_docs=docs,description='Alias a native allocated output.',output_capacity=dict(grid_shape=dict(sizes=['used'],allow_unallocated=False)))])
  self.config['subroutines']=dict(form=dict(symbol='example_form',dimensions=[dict(name='cap',minimum=0)],shapes=dict(grid_shape=['cap']),status_argument='status',invalid_status=9,shape_contract=True,recursive_adapter=True,description='Return reviewed extents.',argument_docs=docs))
  self.config['argument_docs']=dict(cap='output capacity')
  self.policy['array_groups']['optional'].update(output_dimensions=dict(form=dict(cap=0)),dimension_defaults={},input_names={})
  self.emit()
 def emit(self):
  outputs=forward_bridges.artifacts(self.bridge,self.root)
  for p,t in outputs.items():p.write_text(t,encoding='ascii')
  return outputs
 def test_reject_unaliased_intrinsics_and_unreviewed_outputs(self):
  text=self.source.read_text();self.assertIn('shape=fb_capacity_grid_shape',text);self.assertIn('shape(grid_shape)',text)
  b=copy.deepcopy(self.bridge);e=b['entries'][0];e.pop('argument_names')
  e['shapes']={'shape':['cap']};e['argument_docs']['shape']=e['argument_docs'].pop('grid_shape')
  e['output_capacity']['shape']=e['output_capacity'].pop('grid_shape')
  with self.assertRaisesRegex(ValueError,'shadow intrinsics'):forward_bridges.artifacts(b,self.root)
  b=copy.deepcopy(self.bridge);b['entries'][0].pop('output_capacity')
  with self.assertRaises(ValueError):forward_bridges.artifacts(b,self.root)
 @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
 def test_checked_optimized_c_cpp_python(self):
  outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
  for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t,encoding='ascii')
  (self.root/'check.py').write_text('''import ctypes as C,sys,os,shutil
import numpy as np
sys.path.insert(0,sys.argv[1]);from example._generated import Optional
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Optional(C.CDLL(sys.argv[2]))
r=api.form(3);assert r.status==9 and r.outputs['used']==3
r=api.form(3,cap=4);assert r.status==0;np.testing.assert_array_equal(r.outputs['grid_shape'],[1,2,3,0])
assert api.form(3,cap=1).status==9
r=api.form(0);assert r.status==0 and r.outputs['used']==0
assert api.form(-1).status==1
''',encoding='ascii')
  header=(self.root/'adapter.h').read_text();names=re.findall(r'\barg_(\w+)\b',re.search(r'void example_form\(([^;]+)\);',header)[1])
  def call(n,cap):
   args=dict(n=n,cap=cap,grid_shape='out',used='&used',status='&status')
   return 'example_form('+','.join(args[n] for n in names)+');'
  client=self.root/'client.c';client.write_text('\n'.join(['#include "adapter.h"','int main(void){int status,used,out[4];',call('3','0'),'if(status!=9||used!=3)return 1;',call('3','4'),'if(status||used!=3||out[2]!=3||out[3]!=0)return 2;',call('3','1'),'if(status!=9||used!=3)return 3;',call('0','0'),'if(status||used)return 4;','return 0;}'])+'\n',encoding='ascii')
  for profile,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
   folder=self.root/profile;folder.mkdir();lib=folder/('sample.dll' if os.name=='nt' else 'sample.so')
   run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',lib],folder)
   run(['python',self.root/'check.py',self.root/'python',lib],folder)
   for compiler,standard in (('gcc','c11'),('g++','c++11')):
    if shutil.which(compiler):
     exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror','-I',self.root,client,lib,'-o',exe],folder);run([exe],folder)
