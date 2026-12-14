# SPDX-License-Identifier: MIT
"""Independent source/destination ranks with a related derivative array."""
import copy
import os
import re
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


def provider():
    lines=['module original','use iso_c_binding,only:c_double,c_loc,c_f_pointer','implicit none','private',
        'public::transform','contains','recursive subroutine transform(x,y,g,axes,status)',
        'real(c_double),contiguous,target,intent(in)::x(..)',
        'complex(c_double),contiguous,target,intent(out)::y(..),g(..)',
        'integer,intent(in),optional::axes(:)','integer,intent(out)::status',
        'real(c_double)::value','real(c_double),pointer::xp(:)',
        'complex(c_double),pointer::yp(:),gp(:)',
        'status=3','if(rank(g)/=rank(y)+1)return','value=0',
        'if(size(x)>0)then','call c_f_pointer(c_loc(x),xp,[size(x)])','value=sum(xp)','end if',
        'value=value+rank(x)+100*rank(y)','if(present(axes))value=value+sum(axes)']
    for array in ('y','g'):
        lines+=['if(size('+array+')>0)then','call c_f_pointer(c_loc('+array+'),'+array+'p,[size('+array+')])',
                array+'p=cmplx(value,-value,c_double)','end if']
    return '\n'.join(lines+['status=0','end subroutine','end module'])+'\n'


class IndependentRankTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture();self.native=self.root/'native.f90';self.native.write_text(provider())
        shapes=dict(y_shape=['ry'],g_shape=['rg'],x_shape=['rx'],x=['nx'],y=['ny'],g=['ng'],axes=['na'])
        docs={n:'reviewed shape vector or buffer' for n in shapes};docs['status']='completion'
        dispatch=dict(arrays=dict(y='y_shape',g='g_shape',x='x_shape'),minimum_rank=0,maximum_rank=14,
            rank_offsets=dict(g=1),independent_arrays=dict(x=dict(minimum_rank=0,maximum_rank=15)))
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',module='example_optional',
            kind_module='iso_c_binding',kind_name='c_double',status_argument='status',invalid_status=9,
            output='optional.f90',entries=[dict(name='transform',target='transform',shapes=shapes,
                description='Dispatch independent input and output ranks.',argument_docs=docs,rank_dispatch=dispatch)])
        self.config['subroutines']=dict(transform=dict(symbol='example_transform',
            dimensions=[dict(name=n,minimum=0) for n in ('rx','ry','rg','nx','ny','ng','na')],
            shapes=shapes,status_argument='status',invalid_status=9,shape_contract=True,
            recursive_adapter=True,optional_arrays=dict(axes='has_axes'),
            native_array_attributes={n:['contiguous','target'] for n in ('x','y','g')},
            description='Dispatch independent input and output ranks.',argument_docs=dict(docs,has_axes='one when axes is present')))
        self.config['argument_docs']={n:'buffer extent' for n in ('rx','ry','rg','nx','ny','ng','na')}
        self.config['omit_internal_implementations']=['transform']
        self.policy['array_groups']['optional'].update(output_dimensions=dict(transform=dict(ny=0,ng=0)),
            dimension_defaults=dict(transform=dict(na=0)))
        self.emit()

    def emit(self):
        output=forward_bridges.artifacts(self.bridge,self.root)
        for p,t in output.items():p.write_text(t)
        return output

    def test_policy_and_reproducibility(self):
        emitted=self.emit()
        self.assertEqual(emitted,self.emit());generate.generate(self.config,self.root)
        # The emitted call graph must grow with the two intervals, rather than
        # repeating a full native call for every Cartesian rank combination.
        self.assertLess(emitted[self.source].count('call fb_native_transform'),64)
        baseline=copy.deepcopy(self.bridge)
        for rule in ({},{'unknown':dict(minimum_rank=0,maximum_rank=15)},
                     {'y':dict(minimum_rank=0,maximum_rank=15)},
                     {'g':dict(minimum_rank=0,maximum_rank=15)},
                     {'x':dict(minimum_rank=0,maximum_rank=16)},
                     {'x':dict(minimum_rank=True,maximum_rank=15)},
                     {'x':dict(minimum_rank=4,maximum_rank=2)},
                     {'x':dict(minimum_rank=0,maximum_rank=15),'g':dict(minimum_rank=1,maximum_rank=15)}):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['rank_dispatch']['independent_arrays']=rule
            with self.assertRaises(ValueError):self.emit()

    def test_public_interfaces_stay_strict_and_spans_are_preserved(self):
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source,'example_optional')
        api=generate.public_api(self.source,'example_optional',omit_internal_implementations=['transform'])
        lines=self.source.read_text().splitlines()
        declaration=next(n for n in api['transform'].content[1].content
                         if ':: x(' in str(n).lower())
        start,end=declaration.item.span
        self.assertIn('!! shape (nx);',lines[start-1])
        original=self.source.read_text()
        for names in ([],[{}],['missing'],['transform','transform']):
            with self.assertRaises(ValueError):
                generate.public_api(self.source,'example_optional',omit_internal_implementations=names)
        invalid=copy.deepcopy(self.config);invalid['omit_internal_implementations']=None
        with self.assertRaises(ValueError):generate.generate(invalid,self.root)
        self.source.write_text(original.replace(' :: x(:)',' :: x(..)',1))
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source,'example_optional',omit_internal_implementations=['transform'])

    def test_multiple_parents_require_individual_review(self):
        entry=copy.deepcopy(self.bridge['entries'][0]);entry['name']='second'
        self.bridge['entries'].append(entry);self.emit()
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source,'example_optional',omit_internal_implementations=['transform'])
        api=generate.public_api(self.source,'example_optional',omit_internal_implementations=['transform','second'])
        self.assertEqual(set(api),{'transform','second'})
        text=self.source.read_text()
        self.source.write_text(text.replace('end subroutine second','end subroutine'))
        with self.assertRaises(ValueError):
            generate.public_api(self.source,'example_optional',omit_internal_implementations=['transform','second'])

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_all_rank_pairs_c_cpp_python(self):
        output=self.python_outputs();output.update(generate.generate(self.config,self.root))
        for p,t in output.items():p.parent.mkdir(parents=True,exist_ok=True);p.write_text(t)
        (self.root/'check.py').write_text(PYTHON)
        params=re.findall(r'\barg_(\w+)\b',re.search(r'void example_transform\(([^;]+)\);',output[self.root/'adapter.h'])[1])
        values=dict(rx='2',ry='1',rg='2',nx='4',ny='2',ng='4',na='1',x_shape='sx',y_shape='sy',g_shape='sg',
                    x='x',y='y',g='g',axes='axes',has_axes='1',status='&status')
        call='example_transform('+','.join(values[n] for n in params)+');'
        values['rx']='16';values['x_shape']='bad'
        invalid='example_transform('+','.join(values[n] for n in params)+');'
        (self.root/'client.c').write_text('''#include "adapter.h"
int main(void){int status=0,sx[2]={2,2},sy[1]={2},sg[2]={2,2},axes[1]={3},bad[16]={0};
double x[4]={1,2,3,4},y[4]={0},g[8]={0};
'''+call+'''
if(status || y[0]!=115 || y[1]!=-115 || g[6]!=115)return 1;
y[0]=17;g[0]=17;
'''+invalid+'''
if(status!=9 || y[0]!=17 || g[0]!=17)return 2;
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


PYTHON='''import ctypes as C,sys,os,shutil
from pathlib import Path
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
def evaluate(rx,ry,empty=False,axes=None):
 sx=np.array([1]*rx,dtype=np.intc);sy=np.array([1]*ry,dtype=np.intc)
 if empty and rx:sx[0]=0
 x=np.arange(int(np.prod(sx)),dtype=float)+2
 r=api.transform(y_shape=sy,g_shape=np.r_[2,sy].astype(np.intc),x_shape=sx,x=x,axes=axes,ny=1,ng=2)
 assert r.status==0,(rx,ry,r.status)
 v=x.sum()+rx+100*ry+(0 if axes is None else sum(axes))
 np.testing.assert_array_equal(r.outputs['y'],v-1j*v)
 np.testing.assert_array_equal(r.outputs['g'],v-1j*v)
for rx in range(16):
 for ry in range(15):evaluate(rx,ry,axes=[3] if (rx+ry)%2 else None)
evaluate(15,14,empty=True)
y=np.full(1,17+3j);g=np.full(2,17+3j)
for sx,sy,sg,x in (([1]*16,[1],[2,1],[2]),([1],[1]*15,[2]+[1]*15,[2]),
                    ([2],[1],[2,1],[2]),([1],[1],[1],[2]),([-1],[1],[2,1],[2]),
                    ([2147483647]*3,[1],[2,1],[])):
 r=api.transform(x_shape=np.array(sx,np.intc),y_shape=np.array(sy,np.intc),
                 g_shape=np.array(sg,np.intc),x=x,ny=1,ng=2,out={'y':y,'g':g})
 assert r.status==9,(sx,sy,sg,r.status)
 np.testing.assert_array_equal(y,17+3j);np.testing.assert_array_equal(g,17+3j)
with ThreadPoolExecutor(max_workers=4) as pool:
 list(pool.map(lambda k:evaluate(k%16,k%15,axes=[k]),range(48)))
'''


if __name__=='__main__':unittest.main()
