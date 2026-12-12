# SPDX-License-Identifier: MIT
"""Generated SISO/MIMO frequency records and transactional native plan handles."""
import json,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import signal,linalg
from scifort import _generated
from scifort.signal import Signal
from build_library import ROOT
import test_quadrature_c_api as fixture
from signal_design_reference import cropped

W=np.array([.2,.5,1.1])


def matrices(mimo=True,complex_input=False):
    a=np.diag([-1.,-2.]);b=np.array([[1.,.2],[.5,1.]]) if mimo else np.array([[1.],[.5]])
    c=np.array([[1.,.3],[.4,1.]]) if mimo else np.array([[1.,.3]])
    d=np.array([[0.,.1],[.2,0.]]) if mimo else np.zeros((1,1))
    if complex_input:a=a+.03j; b=b.astype(complex);c=c.astype(complex);d=d.astype(complex)
    return dict(zip('abcd',(a,b,c,d)))


def response(values,w,discrete):
    points=np.exp(1j*w) if discrete else 1j*w
    if 'z' in values:
        return values['k']*np.prod(points[:,None]-values['z'],axis=1)/np.prod(points[:,None]-values['p'],axis=1)
    if values['a'].ndim==1:return np.polyval(values['b'],points)/np.polyval(values['a'],points)
    a,b,c,d=(values[n] for n in 'abcd')
    return np.stack([c@linalg.solve(point*np.eye(a.shape[0])-a,b)+d for point in points],axis=-1)


class LTIFrequencyTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90','src/c_api/generated/signal_lti_frequency_generated.f90')
    build_label='lti-frequency-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls);cls.raw=_generated.Signal_lti_frequency(cls.library)
        cls.api=Signal(dict(signal_lti_frequency=cls.raw))
        cls.plan=cls.raw.plan_create().outputs['handle'];cls.addClassCleanup(cls.plan.close)
        assert cls.raw.prepare_mimo_frequency_real(**matrices(),destination=cls.plan).status==0

    def cases(self):
        recipe=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_lti_frequency.json').read_text())
        policy=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups']['signal_lti_frequency']
        for entry in recipe['entries']:
            name=entry['name'];spec=self.raw._specs[name];kw={}
            mimo='_mimo_' in name;source=matrices(mimo=mimo)
            for arg in spec['inputs']:
                meta=spec['metadata'][arg]
                if arg in ('plan','destination'):continue
                if meta.get('optional'):continue
                if meta['rank']:
                    if arg in 'abcd' and meta['rank']==2:value=source[arg]
                    else:value=dict(b=[.2,1.],a=[1.,3.,2.],z=[-.2],p=[-1.,-2.])[arg]
                    value=np.asarray(value,dtype=complex if meta['category']=='complex' else float)
                    if meta['category']=='complex' and arg in ('a','b'):value=value+.03j
                    kw[arg]=value
                else:kw[arg]=1.2+.1j if meta['category']=='complex' else 1.2
            if 'w' in spec['inputs']:kw['w']=W.copy()
            if 'dt' in spec['inputs']:kw['dt']=.3
            for dim in policy.get('output_dimensions',{}).get(name,{}):kw[dim]=4
            yield entry,kw

    def invoke(self,entry,kw,plan=None):
        name=entry['name'];options=dict(kw);handle=None
        if name.startswith('prepare_'):
            handle=self.raw.plan_create().outputs['handle'];options['destination']=handle
        elif 'plan' in self.raw._specs[name]['inputs']:options['plan']=self.plan if plan is None else plan
        try:return getattr(self.raw,name)(**options)
        finally:
            if handle:handle.close()

    def test_all_forty_six_native_entry_points(self):
        count=0
        for entry,kw in self.cases():
            name=entry['name']
            with self.subTest(name=name):
                result=self.invoke(entry,kw);self.assertEqual(result.status,0);count+=1
                if name.startswith('prepare_'):continue
                values=matrices() if name.endswith('_plan') else {n:kw[n] for n in ('a','b','c','d','z','p','k') if n in kw}
                h=response(values,W,name.startswith('d'))
                if '_mimo_' not in name and h.ndim==3:h=h[0,0]
                bode=name.startswith(('bode','dbode'));axis=W/kw['dt'] if name.startswith('dbode') else W
                np.testing.assert_allclose(cropped(result.outputs,'frequencies'),axis,rtol=2e-13)
                if bode:
                    np.testing.assert_allclose(cropped(result.outputs,'magnitude'),20*np.log10(abs(h)),rtol=2e-11,atol=2e-12)
                    np.testing.assert_allclose(cropped(result.outputs,'phase'),np.unwrap(np.angle(h),axis=-1)*180/np.pi,rtol=2e-11,atol=2e-12)
                else:np.testing.assert_allclose(cropped(result.outputs,'response'),h,rtol=2e-11,atol=2e-12)
        self.assertEqual(count,46)

    def test_all_seven_properties_and_lifecycle(self):
        for field,shape in dict(h=(2,2),br=(2,2),cr=(2,2),d=(2,2),analog_log_range=(2,)).items():
            options={'capacity'+str(i+1):v for i,v in enumerate(shape)}
            result=getattr(self.raw,'plan_'+field)(self.plan,**options);self.assertEqual(result.status,0)
            self.assertEqual(result.outputs['value'].shape,shape)
        self.assertEqual(self.raw.plan_status(self.plan).outputs['value'],0)
        self.assertIn(self.raw.plan_method(self.plan).outputs['value'],(0,1))
        h=self.raw.plan_create().outputs['handle']
        self.assertEqual(self.raw.plan_status(h).outputs['value'],1)
        h.close();h.close();self.assertTrue(h.closed)
        with self.assertRaises((ValueError,RuntimeError)):self.raw.plan_status(h)

    def test_transactional_reinitialization_and_capacities(self):
        with self.api.prepare_mimo_frequency(**matrices()) as plan:
            baseline=plan.freqresp(W)[1]
            bad=matrices();bad['a']=np.empty((2,0))
            self.assertEqual(self.raw.prepare_mimo_frequency_real(**bad,destination=plan._handle).status,1)
            np.testing.assert_array_equal(plan.freqresp(W)[1],baseline)
            result=self.raw.freqresp_mimo_plan(plan._handle,w=W)
            self.assertEqual(result.status,9);self.assertEqual(result.outputs['out_response_used3'],3)
            np.testing.assert_array_equal(plan.freqresp(W)[1],baseline)
            for entry,kw in self.cases():
                if entry['name'].startswith('prepare_'):continue
                broken={n:(0 if n.startswith('n_out_') else v) for n,v in kw.items()}
                self.assertEqual(self.invoke(entry,broken,plan._handle).status,9)

    def test_facade_siso_scipy_tuples_and_units(self):
        systems=(([.2,1],[1,3,2]),([-.2],[-1,-2],1.2),tuple(matrices(False).values()))
        for system in systems:
            for method in ('freqresp','bode'):
                actual=getattr(self.api,method)(system,w=W);expected=getattr(signal,method)(system,w=W)
                for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,rtol=2e-11,atol=2e-12)
            for method in ('dfreqresp','dbode'):
                actual=getattr(self.api,method)((*system,.3),w=W)
                expected=getattr(signal,method)((*system,.3),w=W)
                for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,rtol=2e-11,atol=2e-12)
                direct=getattr(self.api,method)(system,w=W,dt=.3)
                for left,right in zip(direct,actual):np.testing.assert_array_equal(left,right)
        self.assertTrue(np.iscomplexobj(self.api.freqresp(systems[0],w=[])[1]))

    def test_mimo_plans_solvers_channels_and_empty_grids(self):
        values=matrices();system=tuple(values.values())
        for solver in ('auto','direct','hessenberg','schur'):
            w,h=self.api.freqresp_mimo(system,w=W,solver=solver,inputs=[1,0,1],outputs=[1,0])
            expected=response(values,W,False)[[1,0]][:,[1,0,1]]
            np.testing.assert_allclose(h,expected,rtol=2e-11,atol=2e-12)
        for complex_input in (False,True):
            values=matrices(complex_input=complex_input)
            for solver in ('hessenberg','schur'):
                with self.api.prepare_mimo_frequency(**values,solver=solver) as plan:
                    self.assertIn(plan.actual_solver,('hessenberg','schur'))
                    self.assertEqual((plan.nstates,plan.ninputs,plan.noutputs),(2,2,2))
                    self.assertEqual(plan.analog_log_range.size,2)
                    self.assertEqual(tuple(v.shape for v in plan.reduced_matrices()),((2,2),)*4)
                    for method in ('freqresp','dfreqresp','bode','dbode'):
                        options=dict(dt=.3) if method.startswith('d') else {}
                        actual=getattr(plan,method)(W,inputs=[1,0,1],outputs=[1,0],**options)
                        expected=getattr(self.api,method+'_mimo')(tuple(values.values()),W,
                            inputs=[1,0,1],outputs=[1,0],solver='direct',**options)
                        for left,right in zip(actual,expected):np.testing.assert_allclose(left,right,rtol=2e-11,atol=2e-12)
                    self.assertEqual(plan.freqresp([])[1].shape,(2,2,0))
                    w,h=plan.freqresp(n=9)
                    np.testing.assert_allclose(h,response(values,w,False),rtol=2e-11,atol=2e-12)
                self.assertTrue(plan.closed)
                with self.assertRaises((ValueError,RuntimeError)):plan.freqresp(W)

    def test_concurrent_independent_and_shared_read_plans(self):
        cases=list(self.cases());gate=Barrier(4,timeout=120)
        def work(_):
            with self.api.prepare_mimo_frequency(**matrices()) as plan:
                for entry,kw in cases:
                    gate.wait();self.assertEqual(self.invoke(entry,kw,plan._handle).status,0)
                gate.wait();np.testing.assert_allclose(self.api.freqresp_mimo(self.shared,w=W)[1],response(matrices(),W,False),rtol=2e-11)
        with self.api.prepare_mimo_frequency(**matrices()) as self.shared:
            with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_layouts_errors_and_output_preservation(self):
        for w in (W.astype('>f8'),np.repeat(W,2)[::2],W[::-1]):
            actual=self.api.freqresp(([.2,1],[1,3,2]),w=w)
            np.testing.assert_allclose(actual[1],response(dict(b=np.array([.2,1]),a=np.array([1,3,2])),w,False))
        for action in (lambda:self.api.freqresp(([1],[1,2]),w=[np.nan]),
            lambda:self.api.dfreqresp(([1],[1,2]),dt=0,w=W),
            lambda:self.api.freqresp_mimo(tuple(matrices().values()),w=W,inputs=[]),
            lambda:self.api.freqresp_mimo(tuple(matrices().values()),w=W,outputs=[2]),
            lambda:self.api.prepare_mimo_frequency(**matrices(),solver='bad')):
            with self.assertRaises((ValueError,TypeError)):action()
        out=np.full((2,2,3),99+3j,order='F')
        options=dict(w=W,n_out_frequencies1=3,n_out_response1=2,n_out_response2=2,n_out_response3=3)
        result=self.raw.freqresp_mimo_plan(self.plan,**options,out=dict(out_response=out))
        self.assertEqual(result.status,0);self.assertIs(result.outputs['out_response'],out)
        out[:]=99+3j
        result=self.raw.freqresp_mimo_plan(self.plan,**dict(options,n_out_frequencies1=0),out=dict(out_response=out))
        self.assertEqual(result.status,9);np.testing.assert_array_equal(out,99+3j)

    def test_c_and_cpp_plan_clients(self):
        header=(ROOT/'include/scifort_generated_signal_lti_frequency.h').read_text()
        declarations=set()
        def call(name,**overrides):
            symbol='scifort_signal_lti_frequency_'+name
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1]
            args=[]
            for declaration in params.split(','):
                arg=re.search(r'arg_(\w+)\s*$',declaration)[1]
                mapping=dict(handle='&handle',destination='handle',plan='handle',status='&status',
                    a='a',b='b',c='c',d='d',w='w',inputs='ii',outputs='oo',
                    out_response='response',out_frequencies='frequencies',value='&value',
                    has_w='1',n_w1='3',n_out_frequencies1='3',n_out_response3='3')
                if arg in overrides:args.append(overrides[arg])
                elif arg in mapping:args.append(mapping[arg])
                elif '*' in declaration:
                    declarations.add('int '+arg+'=0;');args.append('&'+arg)
                elif arg.startswith('n_out_') or re.fullmatch(r'n_[abcd][12]',arg):args.append('1')
                else:args.append('0')
            return symbol+'('+','.join(args)+');'
        statements=[call('plan_create'),'if(status||!handle)return 1;',
            call('prepare_mimo_frequency_real'),'if(status)return 2;',
            call('plan_status'),'if(status||value)return 3;',
            call('freqresp_mimo_plan'),'if(status||fabs(response[0]-1.0/1.04)>1e-13)return 4;',
            call('prepare_mimo_frequency_real',n_a2='0'),'if(status!=1)return 5;',
            call('freqresp_mimo_plan'),'if(status||fabs(response[1]+.2/1.04)>1e-13)return 6;',
            call('plan_destroy'),'if(status||handle)return 7;',call('plan_destroy'),'if(status)return 8;']
        lines=['#include "scifort_generated_signal_lti_frequency.h"','#include <math.h>',
            'int main(void){void *handle=0;int status=0,value=0,ii[1]={0},oo[1]={0};',
            'double a[1]={-1},b[1]={1},c[1]={1},d[1]={0},w[3]={.2,.5,1.1},response[6],frequencies[3];',
            *sorted(declarations),*statements,'return 0;}']
        path=self.folder/'frequency_client.c';path.write_text('\n'.join(lines)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            exe=self.folder/(compiler+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',path,self.path,'-o',exe])
            fixture.run([exe],env=self.environment)

    def test_native_bits_and_existing_frequency_regressions(self):
        for stem in ('signal_frequency_interfaces','signal_lti_frequency','signal_lti_resolvent',
                     'signal_lti_mimo','signal_lti_mimo_plan','signal_lti_schur'):
            source=ROOT/'test'/('test_'+stem+'.f90')
            if stem!='signal_frequency_interfaces':
                text=source.read_text()
                use=('use scifort_kinds, only: dp\n    use scifort_signal_design\n'
                     '    use scifort_signal_lti_frequency')
                text=re.sub(r'use scifort_signal, only : (?:[^\n]*&\n)*[^\n]*',use,text)
                source=self.folder/(stem+'_native.f90');source.write_text(text,encoding='ascii')
            exe=self.folder/(stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],env=self.environment)
