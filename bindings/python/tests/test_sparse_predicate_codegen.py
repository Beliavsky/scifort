# SPDX-License-Identifier: MIT
"""Optional generator integration against SciFort's actual CSR/CSC providers."""
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
import unittest

try:
    import fparser  # noqa: F401 - generation is optional for ordinary package users
except ImportError:
    raise unittest.SkipTest('optional C ABI generator dependencies are required')

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'tools/cabi_generator'))
import forward_bridges
import generate
import generate_python
from generation_cache import GenerationCache
from build_library import run_compiler


def run(command,folder,environment):
    import subprocess
    result=subprocess.run([str(v) for v in command],cwd=folder,env=environment,
                          text=True,capture_output=True)
    if result.returncode:raise RuntimeError(result.stdout+result.stderr)
    return result.stdout


class SparsePredicateIntegrationTests(unittest.TestCase):
    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_actual_csr_csc_predicates_and_generated_clients(self):
        with tempfile.TemporaryDirectory() as temporary:
            root=Path(temporary)
            source=(ROOT/'src/sparse.f90').as_posix()
            bridge=dict(schema_version=1,source=source,native_module='scifort_sparse',
                module='sparse_predicate_bridge',kind_module='scifort_kinds',kind_name='dp',
                status_argument='status',invalid_status=9,output='bridge.f90',entries=[],owned_types={})
            config=dict(schema_version=2,source='bridge.f90',module=bridge['module'],
                kind_module='scifort_kinds',kind_name='dp',wrapper_module='sparse_predicate_api',
                header_guard='SPARSE_PREDICATE_H',functions={},excluded={},subroutines={},
                argument_docs={n:'buffer extent' for n in ('n','m','out_n','out_m')},
                outputs=dict(fortran='adapter.f90',header='adapter.h',coverage='coverage.json'))
            policy=dict(schema_version=1,output_directory='python/sparse_predicate_fixture_pkg',groups={},
                array_groups=dict(sparse=dict(manifests=['arrays.json'],defaults={},output_dimensions={})))
            for family in ('csr','csc'):
                bridge['owned_types'][family]=dict(source=source,module='scifort_sparse',
                    type=family+'_matrix',create=family+'_create',destroy=family+'_destroy',
                    copy_policy='allocatable_value',allocation_status=8,component_types=[])
                handle=dict(type=family,release_symbol='example_'+family+'_destroy')
                for action in ('create','destroy'):
                    config['subroutines'][family+'_'+action]=dict(symbol='example_'+family+'_'+action,
                        dimensions=[],shapes={},scalar_only=True,status_argument='status',invalid_status=9,
                        shape_contract=True,recursive_adapter=True,
                        description='Manage a copied native sparse value.',
                        argument_docs=dict(handle='owning slot',status='call status'),
                        opaque_handles=dict(handle=handle))
                completion=dict(function=dict(source=source,module='scifort_sparse',
                    procedure='valid_'+family),success=True,failure_status=1)
                for operation in ('from_dense','to_dense','valid'):
                    name=family+'_'+operation
                    target='valid_'+family if operation=='valid' else name
                    shapes=dict(dense=['n','m']) if operation=='from_dense' else {}
                    docs=dict(status='zero successful call; native invalid 1; transport/capacity 9')
                    entry=dict(name=name,target=target,description='Exercise actual native '+target+'.',
                               shapes=shapes,argument_docs=docs)
                    native_handles={}
                    if operation=='from_dense':
                        docs.update(dense='copied dense samples; unrestricted nonnegative extents',
                                    destination='live destination, preserved on failure')
                        entry['owned_result']=dict(argument='destination',type=family,completion=completion)
                        native_handles['destination']=handle
                    else:
                        docs['a']='immutable native sparse matrix'
                        entry['owned_arguments']=dict(a=dict(type=family,access='read'))
                        native_handles['a']=handle
                        entry['result_argument']='values'
                        docs['values']='native result in caller-owned storage'
                        if operation=='to_dense':
                            shapes['values']=['out_n','out_m']
                            docs.update(used_n='required row extent',used_m='required column extent')
                            entry['result_capacity']=dict(sizes=['used_n','used_m'],allow_unallocated=False)
                            policy['array_groups']['sparse']['output_dimensions'][name]=dict(out_n=0,out_m=0)
                    dims=list(dict.fromkeys(d for shape in shapes.values() for d in shape))
                    spec=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in dims],
                        shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,
                        recursive_adapter=True,description=entry['description'],argument_docs=dict(docs),
                        opaque_handles=native_handles)
                    if not shapes:spec['scalar_only']=True
                    if operation=='valid':spec['logical_outputs']=dict(values=dict(false=0,true=1))
                    bridge['entries'].append(entry);config['subroutines'][name]=spec
            with GenerationCache():
                outputs=forward_bridges.artifacts(bridge,root)
                for p,text in outputs.items():p.write_text(text,encoding='ascii')
                outputs=generate.generate(config,root)
                for p,text in outputs.items():p.write_text(text,encoding='ascii')
                (root/'arrays.json').write_text(json.dumps(config),encoding='ascii')
                (root/'python.json').write_text(json.dumps(policy),encoding='ascii')
                for p,text in generate_python.artifacts(root/'python.json',root).items():
                    p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text,encoding='ascii')
            (root/'check.py').write_text(PYTHON,encoding='ascii')
            header=(root/'adapter.h').read_text()
            def call(name,**changes):
                args=re.findall(r'\barg_(\w+)\b',re.search(r'void example_'+name+r'\(([^;]+)\);',header)[1])
                values=dict(handle='&h',destination='h',a='h',status='&status',dense='dense',n='2',m='3',
                    out_n='2',out_m='3',used_n='&rows',used_m='&columns',values='values')
                values.update(changes)
                return 'example_'+name+'('+','.join(values[a] for a in args)+');'
            lines=['#include "adapter.h"','int main(void){','void *h=0;',
                'int status,rows,columns,valid;double dense[6]={1,0,0,3,2,0},values[6];']
            for family in ('csr','csc'):
                lines+=[call(family+'_create'),call(family+'_valid',values='&valid'),
                    'if(status||valid)return 1;',call(family+'_from_dense'),
                    'if(status)return 2;',call(family+'_valid',values='&valid'),
                    'if(status||!valid)return 3;',call(family+'_to_dense'),
                    'if(status||rows!=2||columns!=3||values[0]!=1||values[3]!=3||values[4]!=2)return 4;',
                    'values[0]=99;',call(family+'_to_dense',out_n='0',out_m='0'),
                    'if(status!=9||rows!=2||columns!=3||values[0]!=99)return 5;',call(family+'_destroy')]
            lines+=['return 0;}']
            client=root/'client.c';client.write_text('\n'.join(lines)+'\n',encoding='ascii')
            compiler=shutil.which('gfortran')
            environment=dict(os.environ,PATH=str(Path(compiler).parent)+os.pathsep+os.environ['PATH'])
            for profile,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
                folder=root/profile;folder.mkdir()
                library=folder/('sparse.dll' if os.name=='nt' else 'libsparse.so')
                run_compiler(compiler,[*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                    '-shared','-fPIC',ROOT/'src/kinds.f90',ROOT/'src/sparse.f90',root/'bridge.f90',
                    root/'adapter.f90','-o',library],cwd=folder,staging=folder)
                run([sys.executable,root/'check.py',root/'python',library],folder,environment)
                for tool,standard in (('gcc','c11'),('g++','c++11')):
                    if shutil.which(tool):
                        exe=folder/(tool+'.exe')
                        run([tool,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                             '-I',root,client,library,'-o',exe],folder,environment)
                        run([exe],folder,environment)


PYTHON='''import ctypes as C,os,shutil,sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1]);from sparse_predicate_fixture_pkg._generated import Sparse
if os.name=='nt':dll_directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
api=Sparse(C.CDLL(sys.argv[2]))
def work(k):
 for family in ('csr','csc'):
  h=getattr(api,family+'_create')().outputs['handle']
  try:
   assert getattr(api,family+'_valid')(h).outputs['values']==0
   expected=np.array([[1.,0.,2.],[0.,3.,0.]])+k
   dense=expected.copy()
   assert getattr(api,family+'_from_dense')(dense,destination=h).status==0
   dense[:]=99
   assert getattr(api,family+'_valid')(h).outputs['values']==1
   r=getattr(api,family+'_to_dense')(h,out_n=2,out_m=3)
   assert r.status==0
   np.testing.assert_array_equal(r.outputs['values'],expected)
   assert getattr(api,family+'_from_dense')([[np.nan]],destination=h).status==1
   np.testing.assert_array_equal(getattr(api,family+'_to_dense')(h,out_n=2,out_m=3).outputs['values'],expected)
   for shape in ((0,3),(2,0),(0,0)):
    assert getattr(api,family+'_from_dense')(np.empty(shape),destination=h).status==0
    r=getattr(api,family+'_to_dense')(h,out_n=shape[0],out_m=shape[1])
    assert r.status==0 and r.outputs['values'].shape==shape
  finally:h.close()
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
'''
