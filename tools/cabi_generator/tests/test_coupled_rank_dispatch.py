# SPDX-License-Identifier: MIT
"""A shared stencil rank is independent of the image and selected by presence."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import forward_independent_ranks
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double,c_loc,c_f_pointer',
           'implicit none','private','public::evaluate,wide,required_group','contains']
    for name in ('evaluate','wide','required_group'):
        extra=['sizes','origin','axes'] if name=='wide' else []
        optional=',optional' if name!='required_group' else ''
        complex_structure=name=='required_group'
        lines+=['recursive subroutine '+name+'(x,mask,structure,modes,y,status'+
            (','+','.join(extra) if extra else '')+')',
            'real(c_double),contiguous,target,intent(in)::x(..)',
            'logical,intent(in)'+optional+'::mask(..)',
            ('complex' if complex_structure else 'real')+
                '(c_double),contiguous,target,intent(in)'+optional+'::structure(..)',
            'character(len=*),intent(in),optional::modes(:)',
            'real(c_double),intent(out)::y(:)','integer,intent(out)::status']
        lines+=['integer,intent(in),optional::'+n+'(:)' for n in extra]
        lines+=['real(c_double),pointer::xp(:)',
            ('complex' if complex_structure else 'real')+'(c_double),pointer::sp(:)',
            'real(c_double)::value,total',
            'integer::i','status=3','if(size(y)/=2)return','value=rank(x)','total=0',
            'if(size(x)>0)then','call c_f_pointer(c_loc(x),xp,[size(x)])','total=sum(xp)','end if']
        if optional:lines+=['if(present(mask))then']
        lines+=['value=value+100+10*rank(mask)','select rank(mask)']
        for rank in range(16):
            lines+=['rank('+str(rank)+')','value=value+'+('merge(1,0,mask)' if rank==0 else 'count(mask)')]
        lines+=['end select']
        if optional:lines+=['end if','if(present(structure))then']
        lines+=['value=value+1000+100*rank(structure)','if(size(structure)>0)then',
            'call c_f_pointer(c_loc(structure),sp,[size(structure)])',
            'value=value+'+('real(sum(sp),c_double)+aimag(sum(sp))' if complex_structure else 'sum(sp)'),
            'end if']
        if optional:lines+=['end if']
        lines+=['if(present(modes))then','value=value+10000','do i=1,size(modes)',
            'value=value+len_trim(modes(i))','end do','end if']
        for i,n in enumerate(extra,1):
            lines+=['if(present('+n+'))value=value+'+str(i*100000)+'+sum('+n+')']
        lines+=['y=[value,total]','status=0','end subroutine']
    return '\n'.join(lines+['end module',''])


class CoupledRankTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,output='optional.f90',entries=[])
        self.config['subroutines']={};self.config['argument_docs']={}
        self.config['omit_internal_implementations']=['evaluate','wide','required_group']
        self.policy['array_groups']['optional'].update(output_dimensions={},dimension_defaults={})
        for name in ('evaluate','wide','required_group'):
            extras=['sizes','origin','axes'] if name=='wide' else []
            shapes={n:['n'+n] for n in ('x','mask','structure','modes','y',*extras)}
            shapes.update({n+'_shape':['r'+n] for n in ('x','mask','structure')})
            docs={n:'reviewed buffer or shape vector' for n in shapes};docs['status']='completion'
            maximum=15 if name=='evaluate' else 1
            dispatch=dict(arrays={n:n+'_shape' for n in ('x','mask','structure')},
                minimum_rank=0,maximum_rank=maximum,
                independent_arrays=dict(mask=dict(minimum_rank=0,maximum_rank=maximum)),
                coupled_arrays=dict(structure='mask'))
            optional=['modes',*extras]
            if name!='required_group':
                dispatch['optional_arrays']=['mask','structure'];optional+=['mask','structure']
            entry=dict(name=name,target=name,shapes=shapes,argument_docs=docs,
                description='Dispatch an image and coupled stencil inputs.',rank_dispatch=dispatch,
                logical_array_inputs=dict(mask=dict(false=-2,true=5,allocation_status=8)),
                character_array_inputs=dict(modes=dict(choices={'nearest':0,'wrap':1},allocation_status=8)))
            self.bridge['entries'].append(entry)
            dims=list(dict.fromkeys(d for ds in shapes.values() for d in ds))
            policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in dims],
                shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,
                recursive_adapter=True,description=entry['description'],argument_docs=dict(docs),
                native_array_attributes={n:['contiguous','target'] for n in ('x','mask','structure')},
                optional_arrays={n:'has_'+n for n in optional})
            policy['argument_docs'].update({'has_'+n:'zero absent; one present' for n in optional})
            self.config['subroutines'][name]=policy
            self.config['argument_docs'].update({d:'buffer extent or rank-vector length' for d in dims})
            settings=self.policy['array_groups']['optional']
            settings['output_dimensions'][name]=dict(ny=2)
            settings['dimension_defaults'][name]={shapes[n][0]:0 for n in optional}

    def emit(self):
        outputs=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in outputs.items():p.write_text(t)
        return outputs

    def test_review_and_call_counts(self):
        output=self.emit();self.assertEqual(output,self.emit())
        text=output[self.source]
        self.assertLess(text.count('call fb_native_evaluate'),140)
        self.assertLess(text.count('call fb_native_wide'),150)
        self.assertIn('fb_group_rank',text)
        original=copy.deepcopy(self.bridge)
        # Wide consumers may explicitly review up to six optional arrays even
        # when there is only one independently ranked member.
        self.bridge['entries'][1]['rank_dispatch'].pop('coupled_arrays')
        self.bridge['entries'][1]['rank_dispatch']['optional_array_limit']=6
        self.emit()
        self.bridge=copy.deepcopy(original)
        for limit in (None,True,0,7,2):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][1]['rank_dispatch']['optional_array_limit']=limit
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        for rule in (None,{},dict(x='mask'),dict(structure='x'),dict(mask='mask'),
                     dict(structure='missing'),dict(missing='mask'),dict(structure=True),
                     dict(structure='structure')):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['rank_dispatch']['coupled_arrays']=rule
            with self.assertRaises(ValueError):self.emit()
        for rule in (None,[],{},dict(minimum_rank=0,maximum_rank=16)):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['rank_dispatch']['independent_arrays']['mask']=rule
            with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        del self.bridge['entries'][0]['rank_dispatch']['independent_arrays']
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        self.bridge['entries'][0]['rank_dispatch']['rank_offsets']=dict(structure=0)
        with self.assertRaises(ValueError):self.emit()
        self.bridge=copy.deepcopy(original)
        self.bridge['entries'][0]['rank_dispatch']['arrays']['mask']='fb_group_rank'
        with self.assertRaisesRegex(ValueError,'reserved'):self.emit()
        policy=dict(arrays={n:n+'_shape' for n in ('x','a','b','c','d')},
            independent_arrays=dict(a=dict(minimum_rank=0,maximum_rank=15)),
            coupled_arrays={n:'a' for n in ('b','c','d')})
        args=[dict(name=n,type='real(c_double)',attributes=['intent(in)'],optional=False)
              for n in policy['arrays']]
        self.assertEqual(list(forward_independent_ranks.prepare(policy,args)),['a','b','c','d'])
        self.bridge=copy.deepcopy(original)
        self.native.write_text(provider().replace('target,intent(in)::structure','target,intent(out)::structure'))
        with self.assertRaises(ValueError):self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        self.emit();outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for p,t in outputs.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        symbol='example_evaluate'
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',outputs[self.root/'adapter.h'])[1])
        values=dict(nx='2',nmask='2',nstructure='2',nmodes='2',ny='2',rx='2',rmask='1',rstructure='1',
            x_shape='xs',mask_shape='ss',structure_shape='ts',x='x',mask='mask',structure='structure',
            modes='modes',y='y',status='&status',has_mask='1',has_structure='1',has_modes='1')
        def call(changes=None):
            v=dict(values,**(changes or {}));return symbol+'('+','.join(v[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
int main(void){int status,xs[2]={2,1},ss[1]={2},ts[1]={2},bad[2]={1,2},bad2[2]={1,2};
 int mask[2]={5,-2},modes[2]={0,1};double x[2]={2,3},structure[2]={7,11},y[2];
'''+call()+'''
 if(status || y[0]!=11242 || y[1]!=5)return 1;
 y[0]=y[1]=73;
'''+call(dict(rstructure='2',structure_shape='bad2'))+'''
 if(status!=9 || y[0]!=73 || y[1]!=73)return 2;
'''+call(dict(has_mask='0',mask_shape='bad'))+'''
 if(status || y[0]!=11131)return 3;
'''+call(dict(has_mask='0',has_structure='0',mask_shape='bad',structure_shape='bad2'))+'''
 if(status || y[0]!=10013)return 4;
 mask[0]=6;y[0]=y[1]=73;
'''+call()+'''
 if(status!=9 || y[0]!=73 || y[1]!=73)return 5;
 return 0;}
''')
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


PYTHON='''import ctypes as C,itertools,sys,os,shutil
from pathlib import Path
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def shape(rank,empty=False):
 s=np.ones(rank,dtype=np.intc)
 if rank:s[0]=0 if empty else 2
 return s
def check(rx,rs,pm,ps,empty=False):
 xs,ss=shape(rx,empty),shape(rs,empty)
 x=np.arange(int(np.prod(xs)),dtype=float)+1
 n=int(np.prod(ss));mask=np.full(n,5,np.intc);structure=np.arange(n,dtype=float)+1
 result=api.evaluate(xs,ss if pm else [-99],ss.copy() if ps else [-98],x,
     mask=mask if pm else None,structure=structure if ps else None,modes=[0,1])
 assert result.status==0
 v=rx+10011+(100+10*rs+n if pm else 0)+(1000+100*rs+sum(structure) if ps else 0)
 np.testing.assert_array_equal(result.outputs['y'],[v,sum(x)])
 return v
for rx,rs in itertools.product(range(16),repeat=2):
 for pm,ps in itertools.product((False,True),repeat=2):
  check(rx,rs,pm,ps)
  if rx and rs:check(rx,rs,pm,ps,True)
for name in ('evaluate','required_group'):
 f=getattr(api,name)
 s=[7+2j,11+3j] if name=='required_group' else [7.,11.]
 r=f([2],[2],[2],[1.,2.],mask=[5,-2],structure=s,modes=None)
 assert r.status==0
 np.testing.assert_array_equal(r.outputs['y'],[1235 if name=='required_group' else 1230,3])
 out=np.full(2,73.)
 r=f([2],[2],[1,2],[1.,2.],mask=[5,-2],structure=s,modes=None,out={'y':out})
 assert r.status==9
 np.testing.assert_array_equal(out,73.)
for flags in itertools.product((False,True),repeat=6):
 pm,ps,pmo,*pe=flags
 kw={n:([3] if p else None) for n,p in zip(('sizes','origin','axes'),pe)}
 r=api.wide([2],[2] if pm else [-99],[2] if ps else [-98],[1.,2.],
     mask=[5,-2] if pm else None,structure=[7.,11.] if ps else None,
     modes=[0] if pmo else None,**kw)
 assert r.status==0
 v=1+(111 if pm else 0)+(1118 if ps else 0)+(10007 if pmo else 0)
 v+=sum(i*100000+3 for i,p in enumerate(pe,1) if p)
 np.testing.assert_array_equal(r.outputs['y'],[v,3])
r=api.wide([2],[-99]*16,[-98]*17,[1.,2.],mask=None,structure=None,modes=None)
assert r.status==0 and r.outputs['y'][0]==1
r=api.evaluate([2],[2],[3],[1.,2.],mask=[5,-2],structure=[1.,2.,3.],modes=None)
assert r.status==0 and r.outputs['y'][0]==1218
with ThreadPoolExecutor(max_workers=4) as pool:
 list(pool.map(lambda i:check(i%16,(i*3)%16,i%2==0,i%3==0),range(64)))
'''

del _Fixture

if __name__=='__main__':unittest.main()
