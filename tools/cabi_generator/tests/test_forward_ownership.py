# SPDX-License-Identifier: MIT
"""Shared box identity across independent native providers and C/Python groups."""
import copy,json,os,re,shutil,subprocess,sys,unittest
import test_forward_owned_results as fixture
from test_generator import run
import forward_bridges,forward_ownership,generate,generate_python
import generation_cache
import pipeline


class OwnershipRegistryTests(unittest.TestCase):
    setup_fixture=fixture.OwnedResultTests.setup_fixture
    emit=fixture.OwnedResultTests.emit

    def setUp(self):
        fixture.OwnedResultTests.setUp(self)
        self.registry=dict(schema_version=1,module='example_owners',status_argument='status',
            owned_types=self.bridge.pop('owned_types'),output='owners.f90')
        self.path=self.root/'owners.json';self.write_registry()
        self.bridge['ownership_registry']='owners.json'
        self.owners=copy.deepcopy(self.config)
        self.owners.update(source='owners.f90',module='example_owners',wrapper_module='example_owner_api',
            header_guard='EXAMPLE_OWNERS_H',outputs=dict(fortran='owner_api.f90',header='owners.h',coverage='owner_coverage.json'))
        self.owners['subroutines']={}
        self.owners['excluded']={prefix+label:'Internal Fortran ownership type; C uses opaque handles.'
            for prefix in ('fb_owned_box_','fb_owned_type_') for label in self.registry['owned_types']}
        self.config['opaque_releases']=['owners_c.json']
        for name in ('counter_create','counter_destroy','other_create','other_destroy'):
            self.owners['subroutines'][name]=self.config['subroutines'].pop(name)
        self.foreign_source=self.root/'foreign.f90'
        self.foreign_source.write_text('''module different_provider
use original,only:counter,shifted
implicit none
private
public::advance
contains
recursive function advance(source,delta) result(out)
 type(counter),intent(in)::source !! read-only input value
 integer,intent(in)::delta !! nonnegative increment
 type(counter)::out
 out=shifted(source,delta)
end function
end module
''',encoding='ascii')
        docs=dict(source='original value',delta='increment',destination='replacement destination',info='native or bridge status')
        self.foreign=dict(schema_version=1,source='foreign.f90',native_module='different_provider',module='example_foreign',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='info',invalid_status=9,
            output='foreign_bridge.f90',ownership_registry='owners.json',entries=[dict(name='advance',target='advance',
                description='Return a value through shared native ownership.',shapes={},argument_docs=docs,
                owned_arguments=dict(source=dict(type='counter',access='read')),
                owned_result=dict(argument='destination',type='counter',completion=dict(method='code')))])
        self.foreign_c=dict(schema_version=2,source='foreign_bridge.f90',module='example_foreign',
            kind_module='iso_c_binding',kind_name='c_double',wrapper_module='example_foreign_api',
            header_guard='EXAMPLE_FOREIGN_H',functions={},excluded={},argument_docs={},opaque_releases=['owners_c.json'],
            outputs=dict(fortran='foreign_api.f90',header='foreign.h',coverage='foreign_coverage.json'),
            subroutines=dict(advance=dict(symbol='example_advance',dimensions=[],shapes={},scalar_only=True,
                status_argument='info',invalid_status=9,shape_contract=True,recursive_adapter=True,
                description='Transform a shared native value.',argument_docs=docs,opaque_handles={
                    n:dict(type='counter',release_symbol='example_counter_destroy') for n in ('source','destination')})))
        self.emit();self.emit_foreign()
        for name,config in (('arrays',self.config),('owners_c',self.owners),('foreign_c',self.foreign_c)):
            (self.root/(name+'.json')).write_text(json.dumps(config))

    def write_registry(self):self.path.write_text(json.dumps(self.registry),encoding='ascii')

    def emit_foreign(self):
        result=forward_bridges.artifacts(self.foreign,self.root)
        for path,text in result.items():path.write_text(text,encoding='ascii')
        return result

    def test_shared_identity_and_rejections(self):
        first=self.emit();second=self.emit_foreign()
        self.assertEqual(first[self.root/'owners.f90'],second[self.root/'owners.f90'])
        self.assertEqual(len(first),2);self.assertEqual(len(second),2)
        for text in (first[self.source],second[self.root/'foreign_bridge.f90']):
            self.assertIn('use example_owners, only: fb_owned_type_counter,fb_owned_box_counter',text)
            self.assertNotIn('type :: fb_owned_box_counter',text)
            self.assertNotIn('subroutine counter_create',text)
        baseline=copy.deepcopy(self.registry)
        for changes in (dict(schema_version=True),dict(module='original'),dict(status_argument='fb_status'),
                        dict(output='native.f90'),dict(output='owners.json'),dict(output='owners.txt')):
            self.registry=copy.deepcopy(baseline);self.registry.update(changes);self.write_registry()
            with self.assertRaises(ValueError):forward_ownership.prepare(self.path,self.root)
        self.registry=baseline;self.write_registry()
        baseline=copy.deepcopy(self.foreign)
        for changes in (dict(owned_types=self.registry['owned_types']),dict(ownership_registry=None),
                        dict(ownership_registry=''),dict(module='example_owners'),dict(output='owners.f90')):
            self.foreign=copy.deepcopy(baseline);self.foreign.update(changes)
            with self.assertRaises(ValueError):self.emit_foreign()
        self.foreign=baseline;self.emit_foreign()

    def test_release_dependencies_and_cached_validation(self):
        baseline=copy.deepcopy(self.foreign_c)
        for refs in (None,[],{},[4],['owners_c.json','./owners_c.json']):
            config=copy.deepcopy(baseline);config['opaque_releases']=refs
            with self.assertRaises(ValueError):generate.generate(config,self.root)
        for output in ('owners_c.json','owners.f90','owner_api.f90'):
            config=copy.deepcopy(baseline);config['outputs']['fortran']=output
            with self.assertRaises(ValueError):generate.generate(config,self.root)
        path=self.root/'owners_c.json';good=path.read_text();bad=copy.deepcopy(self.owners)
        for name,rule in bad['subroutines'].items():
            if name.startswith('counter_'):rule['opaque_handles']['handle']['type']='different'
        hidden=copy.deepcopy(self.policy)
        hidden['array_groups']=dict(foreign=dict(manifests=['foreign_c.json'],defaults={}))
        policy=self.root/'hidden_owner_python.json';policy.write_text(json.dumps(hidden))
        with generation_cache.GenerationCache(self.root/'cache'):
            generate.generate(self.foreign_c,self.root)
            generate_python.artifacts(policy,self.root)
            path.write_text(json.dumps(bad))
            with self.assertRaises(ValueError):generate.generate(self.foreign_c,self.root)
            with self.assertRaises(ValueError):generate_python.artifacts(policy,self.root)
            path.write_text(good)
            generate.generate(self.foreign_c,self.root)
            native=self.root/'owners.f90';source=native.read_text()
            native.write_text(source.replace('integer, intent(out) :: status','real, intent(out) :: status'))
            with self.assertRaises(ValueError):generate.generate(self.foreign_c,self.root)
            native.write_text(source)
        owner=copy.deepcopy(self.owners);owner['opaque_releases']=['foreign_c.json']
        path.write_text(json.dumps(owner))
        with self.assertRaises(ValueError):generate.generate(self.foreign_c,self.root)
        path.write_text(good)

    def test_registry_cli_checks_are_nonwriting(self):
        command=[sys.executable,forward_ownership.__file__,self.path,'--root',self.root,'--check']
        output=self.root/'owners.f90';before=output.stat().st_mtime_ns
        run(command,self.root);self.assertEqual(output.stat().st_mtime_ns,before)
        output.write_text(output.read_text()+'! stale\n')
        before=output.stat().st_mtime_ns
        result=subprocess.run([str(x) for x in command],capture_output=True,text=True)
        self.assertNotEqual(result.returncode,0);self.assertEqual(output.stat().st_mtime_ns,before)

    def test_pipeline_includes_unexposed_release_owner_and_rejects_missing_owner(self):
        policy=copy.deepcopy(self.policy)
        policy['array_groups']=dict(foreign=dict(manifests=['foreign_c.json'],defaults={}))
        (self.root/'consumer_python.json').write_text(json.dumps(policy))
        batch=self.root/'batch.json';batch.write_text(json.dumps(['scalar.json','foreign_c.json','owners_c.json']))
        config=dict(schema_version=1,c_manifests='batch.json',python_policy='consumer_python.json',
            source_directories=['.'],build_manifest='plan.json',coverage_report='interfaces.json',
            aggregate_header='all.h',aggregate_header_guard='EXAMPLE_ALL_H')
        path=self.root/'pipeline.json';path.write_text(json.dumps(config))
        outputs=pipeline.artifacts(path,self.root)
        plan=json.loads(outputs[self.root/'plan.json'])
        self.assertIn('owner_api.f90',plan['sources'])
        self.assertLess(plan['sources'].index('owners.f90'),plan['sources'].index('foreign_bridge.f90'))
        self.assertNotIn('owners',plan['array_groups'])
        batch.write_text(json.dumps(['scalar.json','foreign_c.json']))
        with self.assertRaises(ValueError):pipeline.artifacts(path,self.root)

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'compilers required')
    def test_checked_optimized_cross_module_c_cpp_python(self):
        for name,config in (('arrays',self.config),('owners_c',self.owners),('foreign_c',self.foreign_c)):
            (self.root/(name+'.json')).write_text(json.dumps(config))
        self.policy['array_groups']['owners']=dict(manifests=['owners_c.json'],defaults={})
        self.policy['array_groups']['foreign']=dict(manifests=['foreign_c.json'],defaults={})
        path=self.root/'python.json';path.write_text(json.dumps(self.policy))
        outputs=generate_python.artifacts(path,self.root)
        for config in (self.config,self.owners,self.foreign_c):outputs.update(generate.generate(config,self.root))
        for target,text in outputs.items():target.parent.mkdir(parents=True,exist_ok=True);target.write_text(text,encoding='ascii')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=(self.root/'adapter.h').read_text()
        params=re.search(r'void example_make_method\(([^;]+)\);',header)[1]
        names=re.findall(r'arg_(\w+)',params)
        args=dict(n='2',q='0',x='x',mode='0',has_offset='0',offset='0',has_bias='0',bias='x',
                  destination='first',status='&status')
        make='example_make_method('+','.join(args[n] for n in names)+');'
        client='''#include "adapter.h"
#include "owners.h"
#include "foreign.h"
int main(void){void *first=0,*second=0;int status,info,position;double checksum,x[2]={1,2};
example_counter_create(&first,&status);if(status||!first)return 1;
example_counter_create(&second,&status);if(status||!second)return 2;
'''+make+'''
if(status)return 3;
example_advance(first,4,second,&info);if(info)return 4;
example_query(second,&position,&checksum,&status);if(status||position!=7||checksum!=7)return 5;
example_advance(first,-1,second,&info);if(info!=1)return 6;
example_query(second,&position,&checksum,&status);if(status||position!=7)return 7;
example_advance(first,1,first,&info);if(info!=9)return 8;
example_advance(first,1,0,&info);if(info!=9)return 9;
example_counter_destroy(&first,&status);example_counter_destroy(&second,&status);
return 0;}
'''
        (self.root/'client.c').write_text(client,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                self.native,self.root/'owners.f90',self.source,self.foreign_source,self.root/'foreign_bridge.f90',
                self.root/'owner_api.f90',self.root/'adapter.f90',self.root/'foreign_api.f90','-o',library],folder)
            run(['python',self.root/'check.py',self.root/'python',library],folder)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=folder/(compiler+'.exe');run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',self.root,self.root/'client.c',library,'-o',exe],folder);run([exe],folder)


PYTHON='''import ctypes as C,os,sys,shutil
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
sys.path.insert(0,sys.argv[1]);from example import _generated
if os.name=='nt':directory=os.add_dll_directory(os.path.dirname(shutil.which('gfortran')))
lib=C.CDLL(sys.argv[2]);first=_generated.Optional(lib);second=_generated.Foreign(lib);owners=_generated.Owners(lib)
def query(handle):
 r=first.query(handle);assert r.status==0
 return r.outputs['position'],r.outputs['checksum']
gate=Barrier(4,timeout=120)
def work(i,synchronize=True):
 a=owners.counter_create().outputs['handle'];b=owners.counter_create().outputs['handle']
 wrong=owners.other_create().outputs['handle']
 try:
  assert first.make_method([i,2],0,destination=a).status==0
  for step in range(8):
   if synchronize:gate.wait()
   assert second.advance(a,3,b).status==0
   assert query(a)==(i+2,i+2) and query(b)==(i+5,i+5)
   assert first.shift(b,4,a).status==0
   assert query(a)==(i+9,i+9)
   assert second.advance(a,-1,b).status==1 and query(b)==(i+5,i+5)
   assert second.advance(a,1,a).status==9
   assert first.make_component([i,2],0,destination=a).status==0
  try:second.advance(a,1,wrong)
  except (ValueError,TypeError):pass
  else:raise AssertionError('wrong handle type')
 finally:a.close();b.close();wrong.close()
 try:second.advance(a,1,b)
 except (ValueError,RuntimeError):pass
 else:raise AssertionError('closed handle')
work(0,False)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))
'''
