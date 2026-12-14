# SPDX-License-Identifier: MIT
"""Independent optional ranks compose with callbacks and allocated record outputs."""
import copy
import os
import re
import shutil
import unittest
import test_forward_nd_records as fixture
from test_generator import run
import generate


class OptionalRankTests(fixture.MultidimensionalRecordTests):
    test_reviewed_ranks_and_extent_rejections=None
    test_checked_optimized_c_cpp_python=None

    def setUp(self):
        super().setUp()
        self.configure(2)
        text=self.native.read_text()
        text=text.replace('type(packet) :: values(size(x,1),size(x,2)), flat(size(x))',
            'type(packet),allocatable :: values(:)\ntype(packet) :: flat(size(x))')
        text=text.replace('values=reshape(flat,shape(values))','values=flat')
        text=text.replace('\ncontains\n',INTERFACE+'\ncontains\n',1)
        text=text.replace('automatic(x,mode)','automatic(x,mode,a,b,c,f)')
        text=text.replace('recursive function automatic(x,mode,a,b,c,f) result(values)',
                          'recursive subroutine automatic(x,mode,a,b,c,f,values)')
        text=text.replace('type(packet),allocatable :: values(:)',
                          'type(packet),allocatable,intent(out) :: values(:)')
        text=text.replace('values=flat\nend function','values=flat\nend subroutine')
        text=text.replace('integer,intent(in) :: mode !! failure selection',
            '''integer,intent(in) :: mode !! failure selection
real(c_double),intent(in),optional :: a(..) !! independently ranked real values
complex(c_double),intent(in),optional :: b(..) !! independently ranked complex values
integer,intent(in),optional :: c(..) !! independently ranked integer values
procedure(scalar_function) :: f !! synchronous scalar objective''')
        text=text.replace('integer :: i\n','''integer :: i,rank_code,si
real(c_double) :: sr
complex(c_double) :: sc
rank_code=0
sr=0
sc=0
si=0
if(present(a))then
 sr=sum_real(a)
 rank_code=rank_code+100*(rank(a)+1)
end if
if(present(b))then
 sc=sum_complex(b)
 rank_code=rank_code+10000*(rank(b)+1)
end if
if(present(c))then
 si=sum_integer(c)
 rank_code=rank_code+1000000*(rank(c)+1)
end if
''')
        text=text.replace('flat(i)%index=i','flat(i)%index=i+rank_code')
        text=text.replace('flat(i)%value=2*flat_x(i)',
                          'flat(i)%value=f(flat_x(i))+sr+real(sc,c_double)+si')
        text=text.replace('flat(i)%wave=cmplx(flat_x(i),-flat_x(i),c_double)',
                          'flat(i)%wave=cmplx(flat_x(i),-flat_x(i),c_double)+sc')
        text=text.replace('flat_x=reshape(x,[size(x)])',
                          'if(mode==2)return\nflat_x=reshape(x,[size(x)])')
        sums=[]
        for category,typ,zero in (('real','real(c_double)','0'),
                                  ('complex','complex(c_double)','0'),
                                  ('integer','integer','0')):
            sums+=['recursive function sum_'+category+'(x) result(value)',
                typ+',intent(in) :: x(..) !! arbitrary-rank values',
                typ+' :: value','value='+zero,'select rank(x)',
                'rank(0)','value=x']
            for rank in range(1,16):sums+=['rank('+str(rank)+')','value=sum(x)']
            sums+=['end select','end function']
        text=text.replace('end module','\n'.join(sums)+'\nend module')
        self.native.write_text(text,encoding='ascii')
        entry=self.bridge['entries'][0]
        entry['result_record'].pop('automatic_array')
        entry['output_record']=dict(entry.pop('result_record'),argument='values')
        # The native record output and projected numeric values need distinct names.
        text=text.replace('automatic(x,mode,a,b,c,f,values)',
                          'automatic(x,mode,a,b,c,f,records)')
        text=text.replace('type(packet),allocatable,intent(out) :: values(:)',
                          'type(packet),allocatable,intent(out) :: records(:)'
                          ' !! shape (n), n=size(x); unallocated when mode=2')
        text=text.replace('values=flat','records=flat')
        self.native.write_text(text,encoding='ascii')
        entry['output_record']['argument']='records'
        entry['optional_rank_inputs']={n:dict(shape='shape_'+n,minimum_rank=0,maximum_rank=15)
                                      for n in ('a','b','c')}
        for n in ('a','b','c'):
            entry['shapes'][n]=['n'+n]
            entry['shapes']['shape_'+n]=['rank_'+n]
            entry['argument_docs'][n]='optional flat values in Fortran element order'
            entry['argument_docs']['shape_'+n]='native extents; empty shape represents a scalar'
        entry['argument_docs']['f']='synchronous scalar objective'
        entry['callback_adapters']=dict(f=dict(source='native.f90',module='original',
            interface='scalar_function',category='real',rank=0,lifetime='call',mode='scalar_function'))
        abi=self.config['subroutines']['automatic']
        self.config['omit_internal_implementations']=['automatic']
        abi['shapes']=copy.deepcopy(entry['shapes'])
        abi['dimensions']+=[dict(name=d,minimum=0) for n in ('a','b','c')
                           for d in ('n'+n,'rank_'+n)]
        abi['argument_docs']=dict(entry['argument_docs'],f_context='borrowed objective context')
        abi['optional_arrays']={n:'use_'+n for n in ('a','b','c')}
        abi['native_array_attributes']={n:['contiguous','target'] for n in ('a','b','c')}
        abi['callbacks']=dict(f=dict(interface='fb_scalar_real_function',
            signature='real_to_real',context='f_context'))
        self.config['argument_docs'].update({d:'extent or element count, >=0'
            for n in ('a','b','c') for d in ('n'+n,'rank_'+n)})
        self.config['argument_docs'].update({'use_'+n:'one when the native optional array is present'
                                           for n in ('a','b','c')})
        self.policy['array_groups']['optional']['dimension_defaults']={
            'automatic':{'n'+n:0 for n in ('a','b','c')}}

    def test_policy_review_and_linear_size(self):
        output=self.emit()
        self.assertEqual(output,self.emit())
        source=self.source.read_text()
        self.assertEqual(source.count('select case (size(shape_'),3)
        self.assertLess(len(source.splitlines()),800)
        generate.generate(self.config,self.root)
        original=copy.deepcopy(self.bridge)
        self.bridge['entries'][0]['output_record']['automatic_array']={'argument':'x'}
        with self.assertRaisesRegex(ValueError,'native subroutine entry'):self.emit()
        self.bridge=copy.deepcopy(original)
        for rule in ({},None,dict(a=dict(shape='shape_a',minimum_rank=0,maximum_rank=15))):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['optional_rank_inputs']=rule
            with self.assertRaises(ValueError):self.emit()
        for mutation in (dict(shape='x'),dict(shape='shape_b'),dict(shape='fb_reserved'),
                         dict(shape='values'),dict(shape='used'),
                         dict(minimum_rank=True),dict(minimum_rank=-1),dict(maximum_rank=16)):
            self.bridge=copy.deepcopy(original)
            self.bridge['entries'][0]['optional_rank_inputs']['a'].update(mutation)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=original
        text=self.native.read_text()
        for changed in (text.replace('optional :: a(..)',':: a(..)'),
                        text.replace('intent(in),optional :: a(..)','intent(out),optional :: a(..)'),
                        text.replace('real(c_double),intent(in),optional :: a(..)',
                                     'logical,intent(in),optional :: a(..)')):
            self.native.write_text(changed,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(text,encoding='ascii')

        for attributes in ('intent(in)','allocatable,intent(inout)',
                           'allocatable,intent(out),optional','pointer,intent(out)'):
            self.native.write_text(text.replace('allocatable,intent(out) :: records(:)',
                                               attributes+' :: records(:)'),encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(text.replace('records(:)','records(:,:)'),encoding='ascii')
        with self.assertRaises(ValueError):self.emit()
        self.native.write_text(text,encoding='ascii')

    def test_array_function_requires_subroutine_entry(self):
        text=self.native.read_text()
        text=text.replace('recursive subroutine automatic(x,mode,a,b,c,f,records)',
                          'recursive function automatic(x,mode,a,b,c,f) result(records)')
        text=text.replace('allocatable,intent(out) :: records(:)','allocatable :: records(:)')
        text=text.replace('records=flat\nend subroutine','records=flat\nend function')
        self.native.write_text(text,encoding='ascii')
        entry=self.bridge['entries'][0]
        record=entry.pop('output_record')
        record.pop('argument')
        entry['result_record']=record
        with self.assertRaisesRegex(ValueError,'array function results require a native subroutine'):
            self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_compiled_presence_ranks_callbacks_and_capacities(self):
        outputs=self.emit()
        outputs.update(generate.generate(self.config,self.root))
        outputs.update(self.python_outputs())
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_text(text,encoding='utf-8')
        parameters=re.search(r'void example_automatic\(([^;]+)\);',
                             (self.root/'adapter.h').read_text())[1]
        values=dict(nx1='2',nx2='3',p='6',q='6',r='6',s='6',t='6',x='x',mode='0',
            indices='indices',values='values',waves='waves',codes='codes',accepted='accepted',
            used='&used',status='&status',f='objective',f_context='NULL',
            rank_a='0',shape_a='shape_a',na='1',use_a='1',a='a',
            rank_b='2',shape_b='shape_b',nb='2',use_b='1',b='b',
            rank_c='0',shape_c='shape_c',nc='0',use_c='0',c='c')
        call='example_automatic('+','.join(values[n]
            for n in re.findall(r'\barg_(\w+)\b',parameters))+');'
        client=self.root/'client.c';client.write_text(CLIENT.replace('CALL',call),encoding='ascii')
        script=self.root/'check.py';script.write_text(PYTHON,encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-ftrapv']),('optimized',['-O3'])):
            directory=self.root/label;directory.mkdir()
            library=directory/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2018','-fimplicit-none','-Werror=implicit-interface',
                 '-shared','-fPIC',self.native,self.source,self.root/'adapter.f90','-o',library],directory)
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                executable=directory/(compiler+'.exe')
                run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                     '-I',self.root,client,library,'-o',executable],directory)
                run([executable],directory)
            run(['python',script,self.root/'python',library],directory)


INTERFACE='''
abstract interface
 function scalar_function(x) result(y)
  import c_double
  implicit none
  real(c_double),intent(in) :: x !! evaluation point
  real(c_double) :: y !! objective value
 end function
end interface
'''

CLIENT='''#include "adapter.h"
#include <stddef.h>
static double objective(double x,void *context){(void)context;return 2*x;}
int main(void){
double x[6]={1,2,3,4,5,6},a[1]={3},b[4]={2,1,4,2},values[6],waves[12];
int shape_a[1]={0},shape_b[2]={1,2},shape_c[1]={0},c[1]={0};
int indices[6],codes[6],accepted[6],used,status;
CALL
if(status || used!=6)return 1;
for(int i=0;i<6;i++){
 if(indices[i]!=i+1+100+30000 || values[i]!=2*x[i]+9)return 2;
 if(waves[2*i]!=x[i]+6 || waves[2*i+1]!=-x[i]+3)return 3;
}
return 0;}
'''

PYTHON='''import ctypes as C,sys,os,shutil,itertools
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
if os.name=='nt':_dll=os.add_dll_directory(str(Path(shutil.which('gfortran')).parent))
sys.path.insert(0,sys.argv[1])
from example._generated import Optional
api=Optional(C.CDLL(sys.argv[2]))
x=np.arange(6.).reshape((2,3),order='F')
def invoke(arrays,f=lambda z:2*z,**options):
 args=dict(x=x,mode=0,f=f,p=6,q=6,r=6,s=6,t=6)
 for name,a in zip(('a','b','c'),arrays):
  args['shape_'+name]=np.array([] if a is None else a.shape,dtype=np.int32)
  args[name]=None if a is None else a.ravel(order='F')
 args.update(options)
 return api.automatic(**args)
def check(arrays):
 r=invoke(arrays)
 assert r.status==0 and r.outputs['used']==6
 code=sum((100,10000,1000000)[i]*(a.ndim+1) for i,a in enumerate(arrays) if a is not None)
 total=sum(a.sum() for a in arrays if a is not None)
 np.testing.assert_array_equal(r.outputs['indices'],np.arange(1,7)+code)
 np.testing.assert_array_equal(r.outputs['values'],2*x.ravel(order='F')+total.real)
 wave=0 if arrays[1] is None else arrays[1].sum()
 np.testing.assert_array_equal(r.outputs['waves'],(1-1j)*x.ravel(order='F')+wave)
 return True
for flags in itertools.product((False,True),repeat=3):
 check(tuple(np.array(i+1,dtype=(np.complex128 if i==1 else np.int32 if i==2 else np.float64))
             if flag else None for i,flag in enumerate(flags)))
for rank in range(16):
 shape=(2,)+(1,)*(rank-1) if rank else ()
 arrays=(np.full(shape,3.),np.full(shape,2+1j),np.full(shape,4,dtype=np.int32))
 check(arrays)
 for i in range(3):check(tuple(a if i==j else None for j,a in enumerate(arrays)))
for i in range(3):
 arrays=[None]*3;arrays[i]=np.empty((1,0,2),dtype=(np.complex128 if i==1 else np.int32 if i==2 else np.float64))
 check(arrays)
check((np.ones((2,1)),np.ones((2,1,1),dtype=complex),np.array(4,dtype=np.int32)))
with ThreadPoolExecutor(max_workers=4) as pool:
 assert all(pool.map(check,[(np.array(3.),np.ones((2,1),dtype=complex),None)]*16))
for shape,a in (([-1],np.array([1.])),([2,2],np.array([1.])),([1]*16,np.ones(1)),
                ([0]+[2147483647]*14,np.empty(0))):
 r=invoke((a,None,None),shape_a=np.array(shape,dtype=np.int32))
 assert r.status==9
 for name in ('indices','values','codes','accepted'):np.testing.assert_array_equal(r.outputs[name],0)
class Failure(BaseException):pass
error=Failure('optional rank callback')
def fail(z):raise error
try:invoke((None,None,None),fail)
except Failure as caught:assert caught is error
else:raise AssertionError('callback exception lost')
def nested(z):
 r=invoke((np.array(2.),None,None))
 assert r.status==0
 return 2*z
assert invoke((None,None,None),nested).status==0
for capacity in ('p','q','r','s','t'):
 r=invoke((np.array(1.),None,None),**{capacity:5})
 assert r.status==9 and r.outputs['used']==6
r=invoke((None,None,None),mode=1)
assert r.status==0
np.testing.assert_array_equal(r.outputs['codes'],-5)
np.testing.assert_array_equal(r.outputs['accepted'],-3)
r=invoke((None,None,None),mode=2)
assert r.status==9 and r.outputs['used']==0
for name in ('indices','values','codes','accepted'):np.testing.assert_array_equal(r.outputs[name],0)
r=invoke((None,None,None),x=np.empty((0,3)),p=0,q=0,r=0,s=0,t=0)
assert r.status==0 and r.outputs['used']==0
waves=np.full(6,99+2j)
r=invoke((np.array(1.),None,None),q=5,out={'waves':waves})
assert r.status==9
np.testing.assert_array_equal(waves,99+2j)
'''
