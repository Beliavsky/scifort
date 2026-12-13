# SPDX-License-Identifier: MIT
"""Independent array-function callback forwarding and numeric-result publication."""
import copy
import os
import shutil
import unittest
from test_optional_arrays import OptionalArrayTests as _Fixture
from test_generator import run
import forward_bridges
import generate


CASES=tuple((a,b,r) for a in ('real','complex') for b in ('real','complex') for r in (1,2,3))


def provider():
    lines=['module original','use iso_c_binding,only:c_double','implicit none','private']
    lines+=['public :: '+mode+'_'+a[0]+b[0]+str(r) for a,b,r in CASES for mode in ('apply','fill')]
    lines+=['public :: total','abstract interface']
    for a,b,r in CASES:
        code=a[0]+b[0]+str(r);dims=','.join([':']*r)
        extents=','.join('size(x,'+str(i)+')' for i in range(1,r+1))
        lines+=['function callback_'+code+'(x) result(y)','import c_double','implicit none',
                a+'(c_double),intent(in) :: x('+dims+') !! input values',
                b+'(c_double) :: y('+extents+')','end function']
    lines+=['end interface','contains']
    for a,b,r in CASES:
        code=a[0]+b[0]+str(r);dims=','.join([':']*r)
        if b=='real':value='x' if a=='real' else 'real(x,c_double)+aimag(x)'
        else:value='cmplx(x,-x,c_double)' if a=='real' else 'x'
        for mode in ('apply','fill'):
            name=mode+'_'+code
            head=('function '+name+'(x,func,status) result(y)' if mode=='apply'
                  else 'subroutine '+name+'(x,func,y,status)')
            lines+=['recursive '+head,a+'(c_double),intent(in) :: x('+dims+') !! input values',
                    'procedure(callback_'+code+')'+(',optional' if mode=='apply' else '')+' :: func !! caller mapping',
                    b+'(c_double),allocatable'+(',intent(out)' if mode=='fill' else '')+' :: y('+dims+') !! mapped values',
                    'integer,intent(out) :: status !! zero success or five for negative input',
                    'allocate(y('+','.join(['0']*r)+'))','status=5','if(any(real(x,c_double)<0))return']
            if mode=='apply':
                lines+=['if(present(func))then','y=func(x)+func(x)','else','y=3*('+value+')+1','end if']
            else:lines+=['y=func(x)']
            lines+=['status=0','end '+('function' if mode=='apply' else 'subroutine')]
    lines+=['recursive function total(x,func,status) result(y)',
            'real(c_double),intent(in) :: x(:) !! input values',
            'procedure(callback_rr1) :: func !! caller mapping',
            'integer,intent(out) :: status !! zero success','real(c_double) :: y',
            'y=sum(func(x))','status=0','end function']
    return '\n'.join(lines+['end module',''])


class ForwardArrayFunctionTests(unittest.TestCase):
    setup_fixture=_Fixture.setUp
    python_outputs=_Fixture.python_outputs

    def setUp(self):
        self.setup_fixture()
        self.native=self.root/'native.f90';self.native.write_text(provider(),encoding='ascii')
        self.bridge=dict(schema_version=1,source='native.f90',native_module='original',
            module='example_optional',kind_module='iso_c_binding',kind_name='c_double',
            status_argument='status',invalid_status=9,entries=[],output='optional.f90')
        self.config['subroutines']={};self.config['argument_docs']={}
        dimensions={}
        for a,b,r in CASES:
            code=a[0]+b[0]+str(r)
            shapes={n:[n+str(i) for i in range(1,r+1)] for n in ('x','y')}
            for mode in ('apply','fill'):
                name=mode+'_'+code
                docs=dict(x='input values',y='mapped values',func='synchronous mapping',status='completion')
                rule=dict(source='native.f90',module='original',interface='callback_'+code,
                          category=a,result_category=b,rank=r,lifetime='call',mode='array_function')
                entry=dict(name=name,target=name,shapes=shapes,description='Map independent arrays.',
                           argument_docs=docs,callback_adapters=dict(func=rule))
                if mode=='apply':entry['result_argument']='y'
                else:entry['allocatable_outputs']=['y']
                self.bridge['entries'].append(entry)
                dims=[d for values in shapes.values() for d in values]
                policy=dict(symbol='example_'+name,dimensions=[dict(name=d,minimum=0) for d in dims],
                    shapes=shapes,status_argument='status',invalid_status=9,description=entry['description'],
                    shape_contract=True,recursive_adapter=True,argument_docs=dict(docs,context='borrowed context'),
                    callbacks=dict(func=dict(interface='fb_pair_function_'+a+'_'+b+'_'+str(r),
                        signature='arrays_to_arrays',context='context',error_status=8,
                        arguments=[dict(category=a,rank=r,intent='in'),dict(category=b,rank=r,intent='out')])))
                if mode=='apply':policy['nullable_callbacks']=['func']
                else:policy.update(allocatable_outputs=['y'],output_error_status=11)
                self.config['subroutines'][name]=policy
                self.config['argument_docs'].update({d:'buffer extent' for d in dims})
                dimensions[name]={d:0 for d in shapes['y']}
        self.policy['array_groups']['optional']['output_dimensions']=dimensions
        rule=dict(source='native.f90',module='original',interface='callback_rr1',
                  category='real',result_category='real',rank=1,lifetime='call',mode='array_function')
        docs=dict(x='input values',y='mapped sum',func='synchronous mapping',status='completion')
        self.bridge['entries'].append(dict(name='total',target='total',shapes=dict(x=['x1']),
            description='Sum a mapped vector.',argument_docs=docs,result_argument='y',callback_adapters=dict(func=rule)))
        self.config['subroutines']['total']=dict(symbol='example_total',dimensions=[dict(name='x1',minimum=0)],
            shapes=dict(x=['x1']),status_argument='status',invalid_status=9,description='Sum a mapped vector.',
            shape_contract=True,recursive_adapter=True,argument_docs=dict(docs,context='borrowed context'),
            callbacks=dict(func=dict(interface='fb_pair_function_real_real_1',signature='arrays_to_arrays',
                context='context',error_status=8,arguments=[dict(category='real',rank=1,intent='in'),
                                                          dict(category='real',rank=1,intent='out')])))
        self.emit()

    def emit(self):
        result=forward_bridges.artifacts(self.bridge,self.root)
        for p,s in result.items():p.write_text(s,encoding='ascii')
        return result

    def test_review_and_rejection(self):
        self.assertEqual(self.emit(),self.emit())
        text=self.source.read_text()
        self.assertIn('nullify(fb_proc_func)',text)
        self.assertIn('nullify(fb_callback_func)',text)
        self.assertIn('fb_callback_func => func',text)
        self.assertIn('call fb_callback_func(fb_values,fb_function_result)',text)
        # The required fill/total callbacks retain direct calls; only the
        # optional apply callbacks need captured pointers.
        self.assertEqual(text.count('call fb_callback_func(fb_values,fb_function_result)'),len(CASES))
        self.assertEqual(text.count('call func(fb_values,fb_function_result)'),len(CASES)+1)
        self.assertNotIn('=> null()',text)
        generate.generate(self.config,self.root)
        baseline=copy.deepcopy(self.bridge)
        for change in (dict(rank=True),dict(rank=0),dict(rank=4),dict(category='integer'),
                       dict(result_category='integer'),dict(result_category='complex'),
                       dict(lifetime='escape'),dict(interface='missing'),dict(module='missing'),
                       dict(source=None),dict(mode='unknown')):
            self.bridge=copy.deepcopy(baseline)
            self.bridge['entries'][0]['callback_adapters']['func'].update(change)
            with self.assertRaises(ValueError):self.emit()
        self.bridge=baseline
        original=provider()
        for text in (original.replace('size(x,1)','size(x,1)+1'),
                     original.replace('intent(in) :: x','intent(inout) :: x'),
                     original.replace('function callback_rr1(x)','pure function callback_rr1(x)'),
                     original.replace('real(c_double) :: y(size(x,1))',
                                      'real(c_double),allocatable :: y(:)'),
                     original.replace('procedure(callback_rr1),optional',
                                      'procedure(callback_rr1),pointer,optional')):
            self.native.write_text(text,encoding='ascii')
            with self.assertRaises(ValueError):self.emit()
        self.native.write_text(original,encoding='ascii');self.emit()

    @unittest.skipUnless(shutil.which('gfortran') and shutil.which('gcc'),'GNU compilers required')
    def test_checked_optimized_c_cpp_python(self):
        outputs=self.python_outputs();outputs.update(generate.generate(self.config,self.root))
        for path,text in outputs.items():
            path.parent.mkdir(parents=True,exist_ok=True);path.write_text(text,encoding='utf-8')
        (self.root/'check.py').write_text(PYTHON,encoding='ascii')
        header=outputs[self.root/'adapter.h']
        import re
        parameters={symbol:re.findall(r'\barg_(\w+)\b',args)
                    for symbol,args in re.findall(r'void (\w+)\(([^;]+)\);',header)}
        lines=['#include "adapter.h"',
               'static int twice(int n,const double*x,int m,double*y,void*p){',
               'int i;(*(int*)p)++;if(n!=m)return 1;',
               'for(i=0;i<n;i++){y[i]=2*x[i];}return 0;}',
               'static int fail(int n,const double*x,int m,double*y,void*p){',
               '(*(int*)p)++;if(n>0 && m>0)y[0]=99*x[0];return 1;}',
               'int main(void){','int status=0,calls=0;',
               'double x[2]={1,2},y[2]={-7,-7};']
        lines+=['(void)&'+symbol+';' for symbol in parameters]
        values=dict(x1='2',y1='2',x='x',y='y',func='0',context='0',status='&status')
        lines+=['example_apply_rr1('+','.join(values[n] for n in parameters['example_apply_rr1'])+');',
                'if(status || y[0]!=4 || y[1]!=7)return 1;',
                'example_fill_rr1('+','.join(values[n] for n in parameters['example_fill_rr1'])+');',
                'if(status!=9)return 2;']
        for mode,count,factor in (('apply',2,4),('fill',1,2)):
            values.update(func='twice',context='&calls')
            lines+=['calls=0;','example_'+mode+'_rr1('+','.join(values[n] for n in parameters['example_'+mode+'_rr1'])+');',
                    'if(status || calls!='+str(count)+' || y[0]!='+str(factor)+' || y[1]!='+str(2*factor)+')return 3;']
            values['func']='fail'
            lines+=['calls=0;y[0]=-7;y[1]=-7;',
                    'example_'+mode+'_rr1('+','.join(values[n] for n in parameters['example_'+mode+'_rr1'])+');',
                    'if(status!=8 || calls!=1 || y[0]!=-7 || y[1]!=-7)return 4;']
        lines+=['return 0;','}']
        (self.root/'client.c').write_text('\n'.join(lines)+'\n',encoding='ascii')
        for label,flags in (('checked',['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv']),('optimized',['-O3'])):
            folder=self.root/label;folder.mkdir();library=folder/('example.dll' if os.name=='nt' else 'example.so')
            run(['gfortran',*flags,'-std=f2008','-fimplicit-none','-Werror=implicit-interface','-shared','-fPIC',
                 self.native,self.source,self.root/'adapter.f90','-o',library],folder)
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
result=api.total([1.,2.,3.],func=lambda v:2*v)
assert result.status==0 and result.outputs['y']==12
for a in ('real','complex'):
 for b in ('real','complex'):
  for rank in (1,2,3):
   code=a[0]+b[0]+str(rank)
   for shape in ((2,)*rank,(0,)+(2,)*(rank-1)):
    x=np.arange(np.prod(shape),dtype=float).reshape(shape)
    if a=='complex':x=x+.5j*x
    metric=lambda v: v.real+v.imag if a=='complex' and b=='real' else v-1j*v if a=='real' and b=='complex' else v
    opts={'y'+str(i+1):n for i,n in enumerate(shape)}
    retained=[]
    def callback(v):
     assert not v.flags.writeable
     retained.append(v)
     return 2*metric(v)
    for mode in ('apply','fill'):
     method=getattr(api,mode+'_'+code)
     result=method(x,func=callback,**opts)
     assert result.status==0,(code,mode,result.status)
     np.testing.assert_array_equal(result.outputs['y'],(4 if mode=='apply' else 2)*metric(x))
     if mode=='apply':
      result=method(x,**opts)
      assert result.status==0
      np.testing.assert_array_equal(result.outputs['y'],3*metric(x)+1)
     if x.size:
      marker=RuntimeError('preserved callback exception')
      out=np.full(shape,-71,dtype=complex if b=='complex' else float,order='F')
      def fail(v):raise marker
      try:method(x,func=fail,out={'y':out},**opts)
      except RuntimeError as error:assert error is marker
      else:raise AssertionError('lost exception')
      np.testing.assert_array_equal(out,-71)
      for wrong in (lambda v:np.ones((1,)*rank),lambda v:np.ones((2,)*(rank+1))):
       try:method(x,func=wrong,**opts)
       except ValueError:pass
       else:raise AssertionError('accepted bad callback shape')
     assert all(np.array_equal(v,x) for v in retained)
   method=getattr(api,'apply_'+code);shape=(2,)*rank
   x=np.ones(shape,dtype=complex if a=='complex' else float)
   opts={'y'+str(i+1):n for i,n in enumerate(shape)}
   def nested(v):
    # Reenter an independent real transport while the outer callback is live.
    value=api.apply_rr1(np.array([1.]),func=lambda z:2*z,y1=1)
    assert value.status==0 and value.outputs['y'][0]==4
    return 2*metric(v)
   np.testing.assert_array_equal(method(x,func=nested,**opts).outputs['y'],4*metric(x))
   def work(k):return method(x,func=lambda v:(k+1)*metric(v),**opts).outputs['y']
   with ThreadPoolExecutor(max_workers=4) as pool:values=list(pool.map(work,range(12)))
   for k,value in enumerate(values):np.testing.assert_array_equal(value,2*(k+1)*metric(x))
'''
