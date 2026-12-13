# SPDX-License-Identifier: MIT
"""Rank-dispatched logical inputs retain portable encodings and presence."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate
import logical_outputs


def provider():
    lines=['module original','implicit none','private','public::evaluate','contains',
        'recursive subroutine evaluate(x,y,status,mask)',
        'logical,intent(in)::x(..)','logical,intent(out)::y(..)',
        'integer,intent(out)::status','logical,intent(in),optional::mask(..)',
        'logical,allocatable::v(:),m(:)','status=1',
        'if(rank(x)/=rank(y))return','if(any(shape(x)/=shape(y)))return',
        'if(present(mask))then',' if(size(mask)/=size(x))return','end if','select rank(x)']
    for rank in range(16):
        lines+=['rank('+str(rank)+')','v=[x]' if rank==0 else 'v=reshape(x,[size(x)])']
    lines+=['end select','if(present(mask))then',' select rank(mask)']
    for rank in range(16):
        lines+=[' rank('+str(rank)+')',' m=[mask]' if rank==0 else ' m=reshape(mask,[size(mask)])']
    lines+=[' end select',' v=v.neqv.m','else',' v=.not.v','end if','select rank(y)']
    for rank in range(16):
        lines+=['rank('+str(rank)+')','y=v(1)' if rank==0 else 'y=reshape(v,shape(y))']
    return '\n'.join(lines+['end select','status=0','end subroutine','end module',''])


class LogicalRankInputTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        shapes={n:[d] for n,d in (('x','nx'),('y','ny'),('mask','nm'),
            ('x_shape','rx'),('y_shape','ry'),('mask_shape','rm'))}
        docs={n:'reviewed input, output or shape vector' for n in shapes};docs['status']='completion'
        entry=dict(name='evaluate',target='evaluate',description='Decode logical rank members.',
            argument_docs=docs,shapes=shapes,rank_dispatch=dict(arrays={n:n+'_shape' for n in ('x','y','mask')},
                minimum_rank=0,maximum_rank=15,optional_arrays=['mask']),
            logical_array_inputs={n:dict(false=-2,true=5,allocation_status=8) for n in ('x','mask')})
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[entry])
        self.config['subroutines']=dict(evaluate=dict(symbol='example_evaluate',
            dimensions=[dict(name=d,minimum=0) for d in ('nx','ny','nm','rx','ry','rm')],
            shapes=shapes,status_argument='status',invalid_status=9,output_error_status=8,
            description='Decode logical rank members.',shape_contract=True,recursive_adapter=True,
            native_array_attributes={n:['contiguous','target'] for n in ('x','y','mask')},
            logical_outputs=dict(y=dict(false=0,true=1,publish_on_error=False)),optional_arrays=dict(mask='has_mask'),
            argument_docs=dict(docs,has_mask='zero absent; one present')))
        self.config['argument_docs']={d:'buffer extent' for d in ('nx','ny','nm','rx','ry','rm')}
        self.config['outputs']['shape_documentation']='shapes.md'
        self.policy['array_groups']['optional'].update(output_dimensions=dict(evaluate=dict(ny=0)),
            dimension_defaults=dict(evaluate=dict(nm=0)))

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t,encoding='ascii')
        return output

    def test_reproducibility_and_fail_closed(self):
        self.assertEqual(self.emit(),self.emit())
        generate.generate(self.config,self.root)
        base=copy.deepcopy(self.bridge)
        for changes in ({'logical_array_inputs':{}},
                        {'logical_array_inputs':dict(mask=dict(false=0,true=1,allocation_status=8))}):
            self.bridge=copy.deepcopy(base);self.bridge['entries'][0].update(changes)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=base
        for before,after in (('logical,intent(in)::x','logical,intent(inout)::x'),
                             ('logical,intent(in)::x','logical(kind=1),intent(in)::x')):
            self.native.write_text(provider().replace(before,after))
            with self.assertRaises(ValueError):self.emit()

    def test_success_only_output_policy_validation(self):
        self.emit();base=copy.deepcopy(self.config)
        for value in (None,0,1,'false',[],{}):
            self.config=copy.deepcopy(base)
            self.config['subroutines']['evaluate']['logical_outputs']['y']['publish_on_error']=value
            with self.assertRaises(ValueError):
                logical_outputs.prepare(self.config['subroutines']['evaluate'],{'y'})
        self.config=base
        output=generate.generate(self.config,self.root)
        self.assertIn('y: publishes only on status 0',output[self.root/'adapter.h'])
        self.assertIn('publish_on_error',output[self.root/'coverage.json'])
        self.assertIn('native failure preserves the caller buffer',output[self.root/'shapes.md'])

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_success_only_required_and_promoted_scalar_outputs(self):
        from test_logical_outputs import LogicalOutputTests
        other=LogicalOutputTests(methodName='runTest');other.setUp();self.addCleanup(other.doCleanups)
        policy=other.config['subroutines']['classify']
        for name in ('positive','nonempty'):policy['logical_outputs'][name]['publish_on_error']=False
        invalid=copy.deepcopy(policy);invalid['logical_outputs']['detail']['publish_on_error']=False
        with self.assertRaises(ValueError):logical_outputs.prepare(invalid,{'positive','nonempty','detail'})
        source=other.source.read_text().replace(' positive=all(x>0)',
            ' if(failed==1)then\n status=2\n return\n end if\n positive=all(x>0)')
        other.source.write_text(source)
        output=generate.generate(other.config,other.root)
        self.assertIn('native failure preserves the caller buffer',output[other.root/'shapes.md'])
        for p,t in output.items():p.write_text(t)
        client=other.root/'client.c'
        client.write_text('''#include "adapter.h"
int main(void){double x[2]={1,2};int status,positive,nonempty,detail;
for(int failed=0;failed<2;failed++){
 positive=nonempty=detail=-71;
 example_classify(2,x,failed,&positive,&status,&nonempty,1,&detail);
 if(status!=failed*2)return 1;
 if(positive!=(failed?-71:12) || nonempty!=(failed?-71:12) || detail!=(failed?-71:12))return 2;
}
return 0;}
''')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=other.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',other.source,other.root/'adapter.f90','-o',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',other.root,client,library,'-o',exe],folder)
                run([exe],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_independently_ranked_optional_masks(self):
        self.bridge['entries'][0]['rank_dispatch']['independent_arrays']=dict(mask=dict(minimum_rank=0,maximum_rank=15))
        self.config['omit_internal_implementations']=['evaluate']
        for category in ('logical','real'):
            if category=='real':
                source=provider().replace('module original','module original\nuse iso_c_binding,only:c_double',1)
                source=source.replace('logical,intent(in),optional::mask','real(c_double),intent(in),optional::mask')
                source=source.replace('m=[mask]','m=[mask>0]').replace('m=reshape(mask,','m=reshape(mask>0,')
                self.native.write_text(source)
                del self.bridge['entries'][0]['logical_array_inputs']['mask']
            self.emit();output=self.python_outputs();output.update(generate.generate(self.config,self.root))
            for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
            script=self.root/'check_independent.py'
            script.write_text(INDEPENDENT_PYTHON if category=='logical' else
                INDEPENDENT_PYTHON[:INDEPENDENT_PYTHON.index('out=np.full')])
            for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
                folder=self.root/(category+'-'+label);folder.mkdir()
                library=folder/('example.dll' if os.name=='nt' else 'example.so')
                run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                     '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],folder)
                run(['python',script,self.root/'python',library],folder)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_clients_all_ranks_and_presence(self):
        self.emit();output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        (self.root/'check.py').write_text(PYTHON)
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_evaluate\(([^;]+)\);',output[self.root/'adapter.h'])[1])
        values=dict(nx='2',ny='2',nm='2',rx='2',ry='2',rm='2',x_shape='shape',y_shape='shape',
            mask_shape='shape',x='x',y='y',mask='mask',has_mask='present',status='&status')
        call='example_evaluate('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
#include <stdio.h>
int main(void){int status=0,shape[2]={2,1},x[2]={5,-2},y[2]={7,7},mask[2]={-2,-2},present=0;
'''+call+'''
if(status || y[0]!=0 || y[1]!=1){printf("first %d %d %d",status,y[0],y[1]);return 1;}
present=1;
'''+call+'''
if(status || y[0]!=1 || y[1]!=0){printf("second %d %d %d",status,y[0],y[1]);return 2;}
mask[0]=3;y[0]=7;y[1]=7;
'''+call+'''
if(status!=9 || y[0]!=7 || y[1]!=7){printf("invalid %d %d %d",status,y[0],y[1]);return 3;}
return 0;}
''')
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
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for rank in range(16):
 for empty in (False,True):
  if rank==0 and empty:continue
  shape=[1]*rank
  if rank:shape[0]=0 if empty else 4
  n=int(np.prod(shape));x=np.where(np.arange(n)%2,5,-2).astype(np.intc)
  dims=np.array(shape,np.intc);mask=np.full(n,-2,np.intc)
  for optional in (None,mask):
   r=api.evaluate(dims,dims.copy(),dims.copy(),x,mask=optional,ny=n)
   assert r.status==0,(rank,empty,r)
   np.testing.assert_array_equal(r.outputs['y'],x==(-2 if optional is None else 5))
out=np.full(4,7,dtype=np.intc)
r=api.evaluate([4],[4],[4],[-2,5,5,-2],mask=[-2,5,3,-2],ny=4,out={'y':out})
assert r.status==9;r=api.evaluate([4],[4],np.empty(0,np.intc),[-2,5,5,-2],mask=None,ny=4)
assert r.status==0
np.testing.assert_array_equal(out,7)
assert api.evaluate([5],[4],[4],[-2,5,5,-2],mask=None,ny=4).status==9
def work(i):
 return api.evaluate([4],[4],[4],[-2,5,5,-2],mask=[-2,5,-2,5],ny=4)
with ThreadPoolExecutor(max_workers=4) as pool:
 for r in pool.map(work,range(20)):
  assert r.status==0
  np.testing.assert_array_equal(r.outputs['y'],[False,False,True,True])
'''


INDEPENDENT_PYTHON='''import ctypes as C,sys
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
for r in range(16):
 dims=np.ones(r,dtype=np.intc);x=np.array([5 if r%2 else -2],np.intc)
 for q in range(16):
  mask_dims=np.ones(q,dtype=np.intc);mask=np.array([5 if q%2 else -2],np.intc)
  result=api.evaluate(dims,dims.copy(),mask_dims,x,mask=mask,ny=1)
  assert result.status==0,(r,q,result)
  np.testing.assert_array_equal(result.outputs['y'],[bool(r%2)^bool(q%2)])
 result=api.evaluate(dims,dims.copy(),[-99],x,mask=None,ny=1)
 assert result.status==0
 np.testing.assert_array_equal(result.outputs['y'],[not bool(r%2)])
out=np.full(1,7,np.intc)
assert api.evaluate([1],[1],[1],[5],mask=[3],ny=1,out={'y':out}).status==9
np.testing.assert_array_equal(out,7)
'''


del _Fixture


if __name__=='__main__':unittest.main()
