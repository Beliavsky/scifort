# SPDX-License-Identifier: MIT
"""Continuous/discrete native models share registry-owned values across providers."""
import json,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import numpy as np
from scipy import signal,linalg
from scifort import _generated
from build_library import ROOT
import test_quadrature_c_api as fixture
from signal_design_reference import cropped

GROUPS=('lti_model_ownership','signal_clti','signal_dlti')
W=np.array([.2,.5,1.1]);T=np.array([0.,.25,.5])


class LTIModelTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple('src/c_api/generated/'+g+'_generated.f90' for g in GROUPS+('signal_lsim','signal_dlsim'))
    build_label='lti-model-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.owners=cls.groups['lti_model_ownership']

    def model_api(self,kind):return self.groups['signal_clti' if kind=='continuous' else 'signal_dlti']
    def create(self,kind):
        result=getattr(self.owners,kind+'_create')();self.assertEqual(result.status,0)
        return result.outputs['handle']
    def make(self,kind,other=False):
        h=self.create(kind);raw=self.model_api(kind)
        a=-2. if other and kind=='continuous' else -1. if kind=='continuous' else .5 if other else .8
        b=.5 if other and kind=='discrete' else 1. if kind=='continuous' else .2
        options=dict(a=np.array([[a]]),b=np.array([[b]]),c=np.array([[1.]]),d=np.array([[0.]]),destination=h)
        if kind=='discrete':options['dt']=.25
        name=('clti' if kind=='continuous' else 'dlti')+'_ss_real'
        self.assertEqual(getattr(raw,name)(**options).status,0)
        return h
    def query(self,kind,name,h):
        result=getattr(self.model_api(kind),name)(h);self.assertEqual(result.status,0)
        return result.outputs['value']
    def frequency(self,kind,h):
        result=self.model_api(kind).freqresp_mimo(h,w=W,n_out_frequencies1=3,
            n_out_response1=4,n_out_response2=4,n_out_response3=3)
        self.assertEqual(result.status,0);return cropped(result.outputs,'response')
    def expected(self,kind,other=False):
        z=1j*W if kind=='continuous' else np.exp(1j*W)
        a=-2. if other and kind=='continuous' else -1. if kind=='continuous' else .5 if other else .8
        b=.5 if other and kind=='discrete' else 1. if kind=='continuous' else .2
        return b/(z-a)

    def cases(self,kind):
        group='signal_clti' if kind=='continuous' else 'signal_dlti';raw=self.model_api(kind)
        recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
        py=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups'][group]
        for entry in recipe['entries']:
            if entry['name']=='balanced_truncate':continue
            name=entry['name'];kw={};spec=raw._specs[name]
            for arg in spec['inputs']:
                if arg in ('self','destination','other','controller'):continue
                meta=spec['metadata'][arg]
                if meta.get('optional'):continue
                if meta['rank']:
                    values=dict(num=[1.],den=[1.,1.] if kind=='continuous' else [1.,-.8],
                        z=[-.2],p=[-1.,-2.],a=[[-1.]] if kind=='continuous' else [[.8]],
                        b=[[1.]] if kind=='continuous' else [[.2]],c=[[1.]],d=[[0.]],
                        inputs=[1],outputs=[1],t=T,u=np.ones((3,1)) if meta['rank']==2 else np.ones(3))
                    kw[arg]=np.asarray(values[arg],dtype=dict(real=float,complex=complex,integer=np.intc)[meta['category']])
                    if arg=='u' and meta['category']=='complex':kw[arg]+=0.2j
                else:kw[arg]=.25 if arg=='dt' else 1.2+.1j if meta['category']=='complex' else 1.2
            if 'w' in spec['inputs']:kw['w']=W.copy()
            if 't' in spec['inputs']:kw['t']=T.copy()
            if kind=='discrete' and 'dt' in spec['inputs']:kw['dt']=.25
            for d in py.get('output_dimensions',{}).get(name,{}):kw[d]=8
            if name in ('controllability','observability'):kw.update(n_values1=1,n_values2=1)
            yield entry,kw

    def test_all_seventy_native_entry_points(self):
        count=0
        for kind in ('continuous','discrete'):
            raw=self.model_api(kind);source=self.make(kind);other=self.make(kind,True)
            try:
                for entry,kw in self.cases(kind):
                    name=entry['name'];handles=[];options=dict(kw)
                    for n in ('self','other','controller'):
                        if n in entry.get('owned_arguments',{}):options['model' if n=='self' else n]=source if n=='self' else other
                    dest_kind=None
                    if 'owned_result' in entry:
                        dest_kind=entry['owned_result']['type'];destination=self.create(dest_kind)
                        handles.append(destination);options['destination']=destination
                    try:
                        with self.subTest(kind=kind,name=name):
                            result=getattr(raw,name)(**options);self.assertEqual(result.status,0);count+=1
                            if dest_kind:
                                self.assertEqual(self.query(dest_kind,'get_status',destination),0)
                                actual=self.frequency(dest_kind,destination)
                                if 'method_receiver' not in entry:
                                    point=1j*W if kind=='continuous' else np.exp(1j*W)
                                    if 'num' in kw:expected=np.polyval(kw['num'],point)/np.polyval(kw['den'],point)
                                    elif 'z' in kw:expected=kw['k']*np.prod(point[:,None]-kw['z'],axis=1)/np.prod(point[:,None]-kw['p'],axis=1)
                                    else:expected=kw['c'][0,0]*kw['b'][0,0]/(point-kw['a'][0,0])+kw['d'][0,0]
                                    expected=expected[None,None,:]
                                elif name=='append':
                                    expected=np.zeros((2,2,3),complex);expected[0,0]=self.expected(kind);expected[1,1]=self.expected(kind,True)
                                elif name=='to_discrete':
                                    ad=np.exp(-.25);expected=((1-ad)/(np.exp(1j*W)-ad))[None,None,:]
                                else:
                                    h=self.expected(kind);g=self.expected(kind,True)
                                    expected=(h*g if name=='series' else h+g if name=='parallel' else h/(1+h*g) if name=='feedback' else h)[None,None,:]
                                np.testing.assert_allclose(actual,expected,rtol=4e-10,atol=3e-12)
                            elif name in ('get_status','nstates','ninputs','noutputs','stable'):
                                self.assertEqual(result.outputs['value'],0 if name=='get_status' else 1)
                            elif name in ('controllability','observability'):
                                np.testing.assert_allclose(result.outputs['values'],[[1. if kind=='continuous' or name=='observability' else .2]])
                            elif name in ('freqresp','freqresp_mimo','bode','bode_mimo'):
                                h=self.expected(kind);h=h[None,None,:] if name.endswith('_mimo') else h
                                if name.startswith('bode'):
                                    np.testing.assert_allclose(cropped(result.outputs,'magnitude'),20*np.log10(abs(h)),atol=3e-11)
                                else:np.testing.assert_allclose(cropped(result.outputs,'response'),h,rtol=3e-11)
                            elif name=='gramians':
                                wc=.5 if kind=='continuous' else .2**2/(1-.8**2)
                                np.testing.assert_allclose(cropped(result.outputs,'wc'),[[wc]],rtol=4e-10)
                                np.testing.assert_allclose(result.outputs['out_h2_norm'],np.sqrt(wc),rtol=4e-10)
                            else:
                                t=cropped(result.outputs,'t');self.assertGreaterEqual(t.size,1)
                                expected=np.exp(-t) if name=='impulse' and kind=='continuous' else 1-np.exp(-t) if kind=='continuous' else np.r_[0.,.2*.8**np.arange(t.size-1)] if name=='impulse' else 1-.8**np.arange(t.size)
                                if name.startswith('output_complex'):expected=expected*(1+.2j)
                                y=cropped(result.outputs,'y')
                                np.testing.assert_allclose(y.reshape(t.size,-1)[:,0],expected,rtol=4e-10,atol=3e-12)
                    finally:
                        for h in handles:h.close()
            finally:source.close();other.close()
        self.assertEqual(count,70)

    def test_balanced_truncation_nested_results_and_rollback(self):
        for kind in ('continuous','discrete'):
            source=self.make(kind);destination=self.make(kind,True);raw=self.model_api(kind)
            options=dict(n_out_hsv1=1)
            if kind=='discrete':options.update(n_out_transform1=1,n_out_transform2=1,n_out_inverse1=1,n_out_inverse2=1)
            hsv=.5 if kind=='continuous' else .2/(1-.8**2)
            try:
                before=self.frequency(kind,destination)
                for order in (-1,2):
                    result=raw.balanced_truncate(source,order,destination=destination,**options)
                    self.assertNotEqual(result.status,0)
                    np.testing.assert_array_equal(self.frequency(kind,destination),before)
                insufficient=dict(options,n_out_hsv1=0)
                result=raw.balanced_truncate(source,1,destination=destination,**insufficient)
                self.assertEqual(result.status,9);self.assertEqual(result.outputs['out_hsv_used1'],1)
                np.testing.assert_array_equal(self.frequency(kind,destination),before)
                if kind=='discrete':
                    result=raw.balanced_truncate(source,1,destination=destination,**dict(options,n_out_inverse2=0))
                    self.assertEqual(result.status,9)
                    np.testing.assert_array_equal(self.frequency(kind,destination),before)
                self.assertEqual(raw.balanced_truncate(source,1,destination=source,**options).status,9)
                for order in (1,0):
                    result=raw.balanced_truncate(source,order,destination=destination,**options)
                    self.assertEqual(result.status,0)
                    np.testing.assert_allclose(cropped(result.outputs,'hsv'),[hsv],rtol=3e-9)
                    self.assertAlmostEqual(result.outputs['out_error_bound'],0. if order else 2*hsv,places=8)
                    self.assertEqual(self.query(kind,'nstates',destination),order)
                    expected=self.expected(kind) if order else np.zeros(3)
                    np.testing.assert_allclose(self.frequency(kind,destination)[0,0],expected,rtol=3e-9,atol=3e-12)
                    if kind=='discrete':
                        transform=cropped(result.outputs,'transform');inverse=cropped(result.outputs,'inverse')
                        self.assertEqual(transform.shape,(1,order));self.assertEqual(inverse.shape,(order,1))
                        np.testing.assert_allclose(inverse@transform,np.eye(order),rtol=3e-9)
                np.testing.assert_allclose(self.frequency(kind,source)[0,0],self.expected(kind))
            finally:source.close();destination.close()

    def test_cross_provider_conversion_and_rollback(self):
        analog=self.make('continuous');digital=self.make('discrete')
        try:
            raw=self.model_api('continuous');before=self.frequency('discrete',digital)
            self.assertEqual(raw.to_discrete(analog,-1.,destination=digital).status,1)
            np.testing.assert_array_equal(self.frequency('discrete',digital),before)
            self.assertEqual(raw.to_discrete(analog,.25,destination=digital).status,0)
            self.assertEqual(self.query('discrete','sampling_interval',digital),.25)
            value=self.model_api('discrete').stored_a(digital,capacity1=1,capacity2=1)
            self.assertEqual(value.status,0);np.testing.assert_allclose(value.outputs['value'],[[np.exp(-.25)]],rtol=2e-13)
            with self.assertRaises((ValueError,TypeError)):raw.nstates(digital)
        finally:analog.close();digital.close()

    def test_twelve_discrete_properties_and_lifetime(self):
        model=self.make('discrete');raw=self.model_api('discrete')
        try:
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_dlti.json').read_text())
            self.assertEqual(len(recipe['properties']),12)
            for prop in recipe['properties']:
                caps={d:4 for d in prop['shape']};result=getattr(raw,prop['name'])(model,**caps)
                self.assertEqual(result.status,0)
                field=prop['component'];value=result.outputs['value']
                if prop['sizes']:
                    shape=tuple(int(result.outputs[n]) for n in prop['sizes'])
                    value=value[tuple(slice(0,n) for n in shape)]
                    if field in ('a','b','c','d'):
                        np.testing.assert_allclose(value,[[dict(a=.8,b=.2,c=1.,d=0.)[field]]])
                        if field=='a':
                            value[:]=99
                            again=raw.stored_a(model,capacity1=1,capacity2=1)
                            np.testing.assert_allclose(again.outputs['value'],[[.8]])
                    else:self.assertEqual(value.size,0)
                else:self.assertEqual(value,dict(status=0,dt=.25,representation=3,gain=0j)[field])
            self.assertEqual(self.query('discrete','stored_representation',model),3)
        finally:model.close()
        model.close()
        with self.assertRaises((ValueError,RuntimeError)):raw.nstates(model)

    def test_independent_concurrent_models_and_conversions(self):
        gate=Barrier(4,timeout=120)
        def work(_):
            a=self.make('continuous');d=self.make('discrete')
            try:
                for iteration in range(8):
                    gate.wait();self.assertEqual(self.model_api('continuous').to_discrete(a,.25,destination=d).status,0)
                    self.assertEqual(self.query('discrete','nstates',d),1)
                    self.assertEqual(self.model_api('discrete').gramians(d,n_out_wc1=1,n_out_wc2=1,n_out_wo1=1,n_out_wo2=1).status,0)
            finally:a.close();d.close()
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_native_model_regressions(self):
        # These unchanged native assertions exercise interconnections, reduction
        # and simulation helpers beyond the wrapper's ordinary reference cases.
        for stem in ('signal_clti','signal_clti_gramians','signal_dlti','signal_dlti_minreal','signal_dlti_interconnections','signal_dlti_balanced'):
            source=ROOT/'test'/('test_'+stem+'.f90')
            self.assertTrue(source.is_file(),str(source))
            text=source.read_text()
            use=('use scifort_kinds, only: dp\n    use scifort_signal_clti\n    use scifort_signal_dlti\n'
                '    use scifort_signal_design\n    use scifort_signal_lti_frequency\n'
                '    use scifort_signal_continuous_simulation\n    use scifort_signal_discrete_simulation')
            text=re.sub(r'use scifort_signal, only : (?:[^\n]*&\n)*[^\n]*',use,text)
            target=self.folder/(stem+'_native.f90');target.write_text(text,encoding='ascii')
            exe=self.folder/(stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,target,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],env=self.environment)

    def test_blank_and_zero_state_models_have_distinct_array_results(self):
        for kind in ('continuous','discrete'):
            h=self.create(kind);raw=self.model_api(kind)
            try:
                self.assertEqual(self.query(kind,'get_status',h),1)
                for name in ('controllability','observability'):
                    self.assertEqual(getattr(raw,name)(h,n_values1=0,n_values2=0).status,1)
                # Improper transfer functions remain valid frequency models. Their
                # state-space conversion fails before an unsafe array result is evaluated.
                ctor=getattr(raw,('clti' if kind=='continuous' else 'dlti')+'_tf_real')
                options=dict(num=[1.,1.,1.],den=[1.,1.],destination=h)
                if kind=='discrete':options['dt']=.25
                self.assertEqual(ctor(**options).status,0)
                self.assertEqual(self.query(kind,'get_status',h),0)
                for name in ('controllability','observability'):
                    self.assertEqual(getattr(raw,name)(h,n_values1=0,n_values2=0).status,2)
                self.assertEqual(self.query(kind,'get_status',h),0)
                response=raw.freqresp(h,w=W,n_out_frequencies1=3,n_out_response1=3)
                self.assertEqual(response.status,0)
                z=1j*W if kind=='continuous' else np.exp(1j*W)
                np.testing.assert_allclose(cropped(response.outputs,'response'),(z*z+z+1)/(z+1))
                options=dict(a=np.empty((0,0)),b=np.empty((0,1)),c=np.empty((1,0)),d=np.array([[2.]]),destination=h)
                if kind=='discrete':options['dt']=.25
                self.assertEqual(getattr(raw,('clti' if kind=='continuous' else 'dlti')+'_ss_real')(**options).status,0)
                self.assertEqual(self.query(kind,'nstates',h),0)
                for name in ('controllability','observability'):
                    result=getattr(raw,name)(h,n_values1=0,n_values2=0)
                    self.assertEqual(result.status,0);self.assertEqual(result.outputs['values'].shape,(0,0))
            finally:h.close()

    def test_capacities_empty_grids_and_protected_outputs(self):
        for kind in ('continuous','discrete'):
            model=self.make(kind);raw=self.model_api(kind)
            try:
                options=dict(w=W,n_out_frequencies1=3,n_out_response1=3)
                output=np.full(3,99+3j)
                result=raw.freqresp(model,**options,out=dict(out_response=output))
                self.assertEqual(result.status,0)
                np.testing.assert_allclose(output,self.expected(kind),rtol=3e-12)
                output[:]=99+3j
                result=raw.freqresp(model,**dict(options,n_out_frequencies1=0),out=dict(out_response=output))
                self.assertEqual(result.status,9)
                np.testing.assert_array_equal(output,np.full(3,99+3j))
                self.assertEqual(result.outputs['out_frequencies_used1'],3)
                self.assertEqual(result.outputs['out_response_used1'],3)
                empty=raw.freqresp(model,w=[],n_out_frequencies1=0,n_out_response1=0)
                self.assertEqual(empty.status,0)
                self.assertEqual(cropped(empty.outputs,'response').size,0)
                self.assertEqual(raw.controllability(model,n_values1=0,n_values2=0).status,9)
                np.testing.assert_allclose(self.frequency(kind,model)[0,0],self.expected(kind))
            finally:model.close()

    def test_c_and_cpp_cross_model_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in GROUPS)
        declarations=set()
        def call(symbol,**overrides):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1];args=[]
            for declaration in params.split(','):
                name=re.search(r'arg_(\w+)\s*$',declaration)[1]
                mapping=dict(status='&status',destination='digital',self='analog',model='digital',
                    a='a',b='b',c='c',d='d',dt='.25',w='w',has_w='1',n_w1='3',
                    n_out_frequencies1='3',n_out_response1='3',out_frequencies='frequencies',out_response='response',
                    capacity1='1',capacity2='1',value='value')
                if name in overrides:args.append(overrides[name])
                elif name in mapping:args.append(mapping[name])
                elif '*' in declaration:
                    declarations.add('int '+name+'=0;');args.append('&'+name)
                elif re.fullmatch(r'n_[abcd][12]',name):args.append('1')
                else:args.append('0')
            return symbol+'('+','.join(args)+');'
        operations=[call('scifort_lti_model_continuous_create',handle='&analog'),
            'if(status||!analog)return 1;',call('scifort_lti_model_discrete_create',handle='&digital'),
            'if(status||!digital)return 2;',call('scifort_signal_clti_clti_ss_real',destination='analog'),
            'if(status)return 3;',call('scifort_signal_clti_to_discrete'),'if(status)return 4;',
            call('scifort_signal_dlti_stored_a'),'if(status||fabs(value[0]-exp(-.25))>1e-13||value[1])return 5;',
            call('scifort_signal_dlti_freqresp',self='digital'),'if(status)return 6;',
            'ad=exp(-.25);den=(cos(.2)-ad)*(cos(.2)-ad)+sin(.2)*sin(.2);',
            'if(fabs(response[0]-(1-ad)*(cos(.2)-ad)/den)>1e-13)return 7;',
            call('scifort_signal_clti_to_discrete',dt='0'),'if(status!=1)return 8;',
            call('scifort_signal_dlti_stored_a'),'if(status||fabs(value[0]-exp(-.25))>1e-13)return 9;',
            call('scifort_lti_model_continuous_destroy',handle='&analog'),
            call('scifort_lti_model_discrete_destroy',handle='&digital'),'if(status||analog||digital)return 10;']
        source=['#include <math.h>',*['#include "scifort_generated_'+g+'.h"' for g in GROUPS],
            'int main(void){void *analog=0,*digital=0;int status;double ad,den;',
            'double a[1]={-1},b[1]={1},c[1]={1},d[1]={0},value[2],w[3]={.2,.5,1.1},response[6],frequencies[3];',
            *sorted(declarations),*operations,'return 0;}']
        path=self.folder/'model_client.c';path.write_text('\n'.join(source)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            exe=self.folder/(compiler+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',path,self.path,'-lm','-o',exe])
            fixture.run([exe],env=self.environment)
