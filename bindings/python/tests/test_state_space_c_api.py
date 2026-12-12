# SPDX-License-Identifier: MIT
"""Generated LTI state-space, normalization and discretization contracts."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import signal, linalg
from scifort import _generated
from scifort.signal import Signal
from scifort._state_space import STATE_GROUPS
from build_library import ROOT
import test_quadrature_c_api as fixture
from signal_design_reference import cropped, nearest_root_comparison


def zpk_state_reference(z,p,k):
    # SciPy 1.15.3 zpk2tf coerces conjugate-root numerators to real even for
    # complex gain. Apply the gain after its unit-gain polynomial conversion.
    b,a=signal.zpk2tf(z,p,1.)
    return signal.tf2ss(b*k,a)


class StateSpaceTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in STATE_GROUPS)
    build_label='signal-state-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in STATE_GROUPS}
        cls.api=Signal(cls.groups)

    def cases(self):
        for group in STATE_GROUPS:
            raw=self.groups[group]
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            settings=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups'][group]
            for entry in recipe['entries']:
                name=entry['name'];spec=raw._specs[name];kw={}
                for arg in spec['inputs']:
                    meta=spec['metadata'][arg]
                    if meta.get('optional') and group!='signal_abcd_normalize':continue
                    if meta['rank']:
                        if arg=='matrix':value=[[-1,.2],[0,-2]]
                        elif arg in ('z','p'):value=[-.2] if arg=='z' else [-1,-2]
                        elif arg=='a':value=[1,3,2] if meta['rank']==1 else [[-1,0],[0,-2]]
                        elif arg=='b':
                            value=[.2,1] if meta['rank']==1 else ([[.2,1],[.4,2]]
                                if name.startswith(('tf2ss','normalize','cont2discrete_tf')) else [[1],[1]])
                        elif arg=='c':value=[[1,1]]
                        elif arg=='d':value=[[0]]
                        else:self.fail(arg)
                        dtype=dict(real=float,complex=complex,integer=np.intc)[meta['category']]
                        kw[arg]=np.asarray(value,dtype=dtype)
                    else:kw[arg]=dict(dt=.3,k=1.2)[arg]
                    if not meta['rank'] and meta['category']=='complex':kw[arg]=complex(kw[arg],.1)
                for dim in settings.get('output_dimensions',{}).get(name,{}):kw[dim]=4
                yield group,raw,entry,kw

    def compare(self,out,fields,expected):
        for name,value in zip(fields,expected):
            value=np.atleast_1d(value) if name in ('zeros','poles') else value
            actual=cropped(out,name)
            if name in ('zeros','poles'):nearest_root_comparison(actual,np.asarray(value))
            else:np.testing.assert_allclose(actual,value,rtol=3e-10,atol=3e-12)

    def test_all_thirty_four_raw_methods(self):
        count=0
        for group,raw,entry,kw in self.cases():
            name=entry['name']
            with self.subTest(group=group,name=name):
                result=getattr(raw,name)(**kw);self.assertEqual(result.status,0);out=result.outputs
                if group=='signal_matrix_exp':
                    used=tuple(out['exp_matrix_used'+str(i)] for i in (1,2))
                    np.testing.assert_allclose(out['exp_matrix'][:used[0],:used[1]],linalg.expm(kw['matrix']),rtol=2e-13)
                elif group=='signal_tf_normalize':
                    b,a=signal.normalize(kw['b'],kw['a'])
                    self.compare(out,('b','a'),(np.atleast_2d(b),a))
                elif group=='signal_abcd_normalize':self.compare(out,'abcd',[kw[n] for n in 'abcd'])
                elif group=='signal_cont2discrete':
                    if '_ss_' in name:system=tuple(kw[n] for n in 'abcd');fields=tuple('abcd')
                    elif '_tf_' in name:system=(kw['b'],kw['a']);fields=('b','a')
                    else:system=zpk_state_reference(kw['z'],kw['p'],kw['k']);fields=('zeros','poles','gain')
                    expected=signal.cont2discrete(system,kw['dt'])
                    if fields==('zeros','poles','gain'):expected=(*signal.ss2zpk(*expected[:4]),expected[4])
                    self.compare(out,(*fields,'dt'),expected)
                else:
                    target=entry['target']
                    if target=='tf2ss':fields='abcd';expected=signal.tf2ss(kw['b'],kw['a'])
                    elif target=='zpk2ss':fields='abcd';expected=zpk_state_reference(kw['z'],kw['p'],kw['k'])
                    elif target=='ss2tf':fields=('b','a');expected=signal.ss2tf(*(kw[n] for n in 'abcd'))
                    else:fields=('zeros','poles','gain');expected=signal.ss2zpk(*(kw[n] for n in 'abcd'))
                    self.compare(out,fields,expected)
                count+=1
        self.assertEqual(count,34)

    def test_all_abcd_presence_masks_and_present_empty(self):
        matrices=dict(a=np.diag([-1.,-2.]),b=np.ones((2,1)),c=np.ones((1,2)),d=np.zeros((1,1)))
        for category,dtype in (('real',float),('complex',complex),('integer',np.intc)):
            method=getattr(self.groups['signal_abcd_normalize'],'abcd_normalize_'+category)
            for mask in range(16):
                kw={n:np.asarray(v,dtype=dtype) for i,(n,v) in enumerate(matrices.items()) if mask&(1<<i)}
                caps={'n_out_'+n+str(i):4 for n in 'abcd' for i in (1,2)}
                result=method(**kw,**caps)
                valid=bool(mask&7) and bool(mask&10) and bool(mask&12)
                self.assertEqual(result.status,0 if valid else 1)
                if valid:self.compare(result.outputs,'abcd',signal.abcd_normalize(**{n.upper():v for n,v in kw.items()}))
            result=method(a=np.empty((0,0),dtype=dtype),d=np.array([[2]],dtype=dtype),
                n_out_a1=0,n_out_a2=0,n_out_b1=0,n_out_b2=1,
                n_out_c1=1,n_out_c2=0,n_out_d1=1,n_out_d2=1)
            self.assertEqual(result.status,0)
            self.assertEqual(cropped(result.outputs,'a').shape,(0,0))
            self.assertEqual(cropped(result.outputs,'b').shape,(0,1))

    def test_concurrent_calls(self):
        cases=list(self.cases());gate=Barrier(4,timeout=120)
        def work(_):
            for group,raw,entry,kw in cases:
                gate.wait();self.assertEqual(getattr(raw,entry['name'])(**kw).status,0)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_facade_conversions_channels_and_complex_inputs(self):
        api=self.api;b=np.array([.2,1.]);a=np.array([1.,3.,2.])
        self.compare_tuple(api.tf2ss(b,a),signal.tf2ss(b,a))
        self.compare_tuple(api.tf2ss([2],[1]),signal.tf2ss([2],[1]))
        self.compare_tuple(api.zpk2ss([],[],2),signal.zpk2ss([],[],2))
        self.compare_tuple(api.zpk2ss([-.2],[-1,-2],1.2),signal.zpk2ss([-.2],[-1,-2],1.2))
        matrices=signal.tf2ss(b,a)
        self.compare_tuple(api.ss2tf(*matrices),signal.ss2tf(*matrices))
        self.compare_tuple(api.normalize(b,a),signal.normalize(b,a))
        for mask in (7,11,13,15):
            kw={n:v for i,(n,v) in enumerate(zip('abcd',matrices)) if mask&(1<<i)}
            self.compare_tuple(api.abcd_normalize(**kw),signal.abcd_normalize(**{n.upper():v for n,v in kw.items()}))
        aa,bb,cc,dd=[v.astype(complex) for v in matrices];aa[0,0]+=.1j
        bb=np.hstack((bb,2*bb));dd=np.hstack((dd,dd));cc=np.vstack((cc,2*cc));dd=np.vstack((dd,dd))
        self.compare_tuple(api.ss2tf(aa,bb,cc,dd,input=1),signal.ss2tf(aa,bb,cc,dd,input=1))
        z,p,k=api.ss2zpk(aa,bb,cc,dd,input=1,output=1)
        ez,ep,ek=signal.ss2zpk(aa,bb,cc[1:2],dd[1:2],input=1)
        nearest_root_comparison(z,np.atleast_1d(ez));nearest_root_comparison(p,np.atleast_1d(ep))
        np.testing.assert_allclose(k,ek,rtol=2e-11)
        self.compare_tuple(api.normalize(b+1j*b,a),signal.normalize(b+1j*b,a))

    def compare_tuple(self,actual,expected,roots=False):
        self.assertEqual(len(actual),len(expected))
        if roots:
            for left,right in zip(actual[:2],expected[:2]):nearest_root_comparison(left,np.atleast_1d(right))
            actual=actual[2:];expected=expected[2:]
        for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,rtol=3e-10,atol=3e-12)

    def test_discretization_methods_and_matrix_exponential(self):
        a=np.array([[-1.,.2],[0,-2.]]);b=np.array([[1.],[.5]]);c=np.array([[1.,.3]]);d=np.zeros((1,1))
        systems=((a,b,c,d),([.2,1],[1,3,2]),([-.2],[-1,-2],1.2))
        for system in systems:
            for method in ('zoh','foh','gbt','bilinear','euler','backward_diff'):
                options=dict(method=method,alpha=.3) if method=='gbt' else dict(method=method)
                self.compare_tuple(self.api.cont2discrete(system,.2,**options),signal.cont2discrete(system,.2,**options),roots=len(system)==3)
        self.compare_tuple(self.api.cont2discrete((a,b,c,d),.2,method='impulse'),
            signal.cont2discrete((a,b,c,d),.2,method='impulse'))
        for matrix in (a,a.astype(complex)+.1j,np.empty((0,0))):
            np.testing.assert_allclose(self.api.matrix_exp_pade(matrix),linalg.expm(matrix),rtol=2e-13,atol=2e-14)
        empty=(np.empty((0,0)),np.empty((0,1)),np.empty((1,0)),np.array([[2.]]))
        self.compare_tuple(self.api.abcd_normalize(a=empty[0],d=empty[3]),empty)
        self.compare_tuple(self.api.cont2discrete(empty,.2),signal.cont2discrete(empty,.2))
        complex_system=(a+.1j,b.astype(complex),c.astype(complex),d.astype(complex))
        self.compare_tuple(self.api.cont2discrete(complex_system,.2),signal.cont2discrete(complex_system,.2))

    def test_capacities_invalid_inputs_layouts_and_output_buffers(self):
        for group,raw,entry,kw in self.cases():
            with self.subTest(name=entry['name']):
                broken=dict(kw)
                for n,v in broken.items():
                    if n.startswith('n_out_') or n.startswith('n_exp_matrix'):broken[n]=0
                self.assertEqual(getattr(raw,entry['name'])(**broken).status,9)
        method=self.groups['signal_state_space'].tf2ss_real
        for b in (np.array([.2,1],dtype='>f8'),np.array([.2,9,1,9])[::2]):
            result=method(b,[1.,3.,2.],n_out_a1=2,n_out_a2=2,n_out_b1=2,n_out_b2=1,
                n_out_c1=1,n_out_c2=2,n_out_d1=1,n_out_d2=1)
            self.assertEqual(result.status,0)
        caps=dict(n_out_a1=2,n_out_a2=2,n_out_b1=2,n_out_b2=1,
            n_out_c1=1,n_out_c2=2,n_out_d1=1,n_out_d2=1)
        buffer=np.full((2,2),99+3j,dtype=complex,order='F')
        result=method([.2,1],[1,3,2],**caps,out=dict(out_a=buffer))
        self.assertEqual(result.status,0);self.assertIs(result.outputs['out_a'],buffer)
        np.testing.assert_allclose(buffer,signal.tf2ss([.2,1],[1,3,2])[0])
        buffer[:]=99+3j
        result=method([.2,1],[1,3,2],**dict(caps,n_out_b1=0),out=dict(out_a=buffer))
        self.assertEqual(result.status,9);np.testing.assert_array_equal(buffer,99+3j)
        self.assertEqual(result.outputs['out_b_used1'],2)
        for args in (([1],[0]),([],[1]),([1],[np.nan])):
            self.assertEqual(method(*args).status,1)
        for action in (lambda:self.api.matrix_exp_pade(np.ones((2,3))),
            lambda:self.api.cont2discrete(([1],[1,2]),-.1),lambda:self.api.abcd_normalize(),
            lambda:self.api.cont2discrete(([1],[1,2]),.1,method='gbt'),
            lambda:self.api.ss2tf([[-1]],[[1]],[[1]],[[0]],input=-1)):
            with self.assertRaises(ValueError):action()

    def test_strict_c_and_cpp_headers(self):
        lines=[]
        for group in STATE_GROUPS:lines.append('#include "scifort_generated_'+group+'.h"')
        lines+=['int main(void){']
        for group in STATE_GROUPS:
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            for symbol,params in re.findall(r'void (\w+)\(([^;]*)\);',header):
                lines+=['{'];args=[];status=None
                for declaration in params.split(','):
                    name=re.search(r'\barg_(\w+)\s*$',declaration)[1]
                    if '*' in declaration:
                        typ='double' if 'double' in declaration else 'int'
                        lines.append(typ+' '+name+'[2]={0,0};');args.append(name)
                        if name in ('status','info'):status=name
                    else:args.append('0')
                lines.append(symbol+'('+','.join(args)+');')
                self.assertIsNotNone(status)
                lines.append('if('+status+'[0]!='+('0' if group=='signal_matrix_exp' else '1&&'+status+'[0]!=9')+')return 1;')
                lines+=['}']
        lines+=['return 0;}'];path=self.folder/'state_client.c';path.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            exe=self.folder/(compiler+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',path,self.path,'-o',exe])
            fixture.run([exe],env=self.environment)

    def test_native_c_bits_and_existing_native_regressions(self):
        for stem in ('signal_state_interfaces','signal_state_space','signal_cont2discrete'):
            source=ROOT/'test'/('test_'+stem+'.f90')
            if stem!='signal_state_interfaces':
                # Compile the unchanged assertions against only their defining
                # providers instead of pulling in the full umbrella module.
                text=source.read_text()
                use=('use scifort_kinds, only: dp\n'
                     '    use scifort_signal_state_space\n'
                     '    use scifort_signal_zpk_conversion\n'
                     '    use scifort_signal_cont2discrete')
                text=re.sub(r'use scifort_signal, only : (?:[^\n]*&\n)*[^\n]*',use,text)
                source=self.folder/(stem+'_native.f90');source.write_text(text,encoding='ascii')
            exe=self.folder/(stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],env=self.environment)
