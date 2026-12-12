# SPDX-License-Identifier: MIT
"""All native LTI simulation overloads through generated C/Python adapters."""
import json,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from scifort import _generated
from build_library import ROOT
import test_quadrature_c_api as fixture
import test_lti_models_c_api as model_fixture
from signal_design_reference import cropped

T=np.arange(4)*.25
GROUPS=('signal_lsim','signal_dlsim')


class SimulationTests(unittest.TestCase):
    roots=model_fixture.LTIModelTests.roots
    build_label=model_fixture.LTIModelTests.build_label
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}

    def cases(self):
        for group in GROUPS:
            raw=self.groups[group];continuous=group=='signal_lsim'
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            defaults=json.loads((ROOT/'bindings/cabi_config/python.json').read_text())['array_groups'][group]['output_dimensions']
            for entry in recipe['entries']:
                name=entry['name'];spec=raw._specs[name];options={};pole=-1. if continuous else .8
                base=1. if continuous else .2;gain=base;amplitude=1.;channels=1
                sos='sos' in spec['inputs']
                if sos and 'u' in spec['inputs'] and spec['metadata']['u']['rank']==2:channels=2
                for arg in spec['inputs']:
                    meta=spec['metadata'][arg];category=meta['category'];rank=meta['rank']
                    dtype=dict(real=float,complex=complex,integer=np.intc,logical=np.intc)[category]
                    if arg=='u':
                        amplitude=1.+.3j if category=='complex' else 1.
                        value=np.ones(4)*amplitude if rank==1 else np.ones((4,channels))*np.arange(1,channels+1)*amplitude
                    elif arg=='a':value=[[pole]] if rank==2 else [1.,-pole]
                    elif arg=='b':
                        gain=base*(1.+.2j) if category=='complex' else base
                        value=[[gain]] if rank==2 else [gain]
                    elif arg=='c':value=[[1.]]
                    elif arg=='d':value=[[0.]]
                    elif arg=='z':value=[]
                    elif arg=='p':value=[pole]
                    elif arg in ('g','k'):
                        gain=base*(1.+.2j) if category=='complex' else base;value=gain
                    elif arg=='sos':
                        gain=base*(1.+.2j) if category=='complex' else base
                        value=np.array([[gain,0,0,1,-pole,0]],dtype=dtype)
                        if rank==3:value=np.stack([value,value*np.array([[2,1,1,1,1,1]])],axis=2)
                    elif arg=='t':value=T
                    elif arg=='x0':value=[0.]
                    elif arg=='zi':value=np.zeros((1,2,channels)) if rank==3 else np.zeros((1,2))
                    elif arg=='dt':value=.25
                    elif arg=='n':value=4
                    elif arg=='interp':value=True
                    else:raise AssertionError((name,arg))
                    options[arg]=np.asarray(value,dtype=dtype) if rank else value
                options.update({d:8 for d in defaults[name]})
                yield group,entry,options,pole,gain,amplitude,channels,sos

    def check_case(self,case):
        group,entry,options,pole,gain,amplitude,channels,sos=case
        raw=self.groups[group];name=entry['name'];result=getattr(raw,name)(**options)
        self.assertEqual(result.status,0,(group,name,result.status))
        np.testing.assert_allclose(cropped(result.outputs,'t'),T,atol=1e-15)
        impulse='impulse' in name
        if sos:
            excitation=np.zeros(4) if impulse else np.ones(4)
            if impulse:excitation[0]=1
            if 'u' in options:
                excitation=options['u']
                if excitation.ndim==1:excitation=excitation[:,None]
            else:excitation=excitation[:,None]
            expected=[]
            for channel in range(channels):
                sections=options['sos'][:,:,channel] if options['sos'].ndim==3 else options['sos']
                expected.append(signal.sosfilt(np.ascontiguousarray(sections),excitation[:,channel]))
            expected=np.stack(expected,axis=1)
        elif group=='signal_lsim':
            expected=(gain*np.exp(pole*T) if impulse else gain*np.expm1(pole*T)/pole)[:,None]
            if 'u' in options:expected=expected*amplitude
        else:
            expected=(np.r_[0.,gain*pole**np.arange(3)] if impulse else gain*(1-pole**np.arange(4))/(1-pole))[:,None]
            if 'u' in options:expected=expected*amplitude
        actual=cropped(result.outputs,'y')
        if actual.ndim==3:expected=expected[:,:,None]
        np.testing.assert_allclose(actual,expected,rtol=4e-11,atol=4e-13,err_msg=name)
        if 'out_zf' in result.outputs and not sos:self.assertEqual(cropped(result.outputs,'zf').size,0)
        if sos and 'u' in options:
            histories=[];final=[]
            for channel in range(channels):
                sections=options['sos'][:,:,channel] if options['sos'].ndim==3 else options['sos']
                sections=np.ascontiguousarray(sections)
                samples=options['u'][:,channel] if options['u'].ndim==2 else options['u']
                state=np.zeros((1,2),dtype=np.result_type(sections,samples));history=[]
                for sample in samples:
                    history.append(state.reshape(-1).copy())
                    _,state=signal.sosfilt(sections,[sample],zi=state)
                histories.append(np.asarray(history));final.append(state)
            expected_x=np.stack(histories,axis=2) if options['u'].ndim==2 else histories[0]
            expected_zf=np.stack(final,axis=2) if options['u'].ndim==2 else final[0]
            np.testing.assert_allclose(cropped(result.outputs,'x'),expected_x,rtol=4e-11,atol=4e-13)
            np.testing.assert_allclose(cropped(result.outputs,'zf'),expected_zf,rtol=4e-11,atol=4e-13)
        return result

    def test_all_seventy_native_overloads(self):
        count=0
        for case in self.cases():
            with self.subTest(group=case[0],name=case[1]['name']):self.check_case(case);count+=1
        self.assertEqual(count,70)

    def test_optional_absence_empty_times_and_capacity_rollback(self):
        for case in self.cases():
            group,entry,options,*_=case;raw=self.groups[group];name=entry['name']
            spec=raw._specs[name]
            absent={n:v for n,v in options.items() if not spec['metadata'].get(n,{}).get('optional')}
            # Keep response count bounded while exercising absence of time/state inputs.
            if 'n' in spec['inputs']:absent['n']=4
            result=getattr(raw,name)(**absent)
            self.assertEqual(result.status,0,(group,name))
            if 't' in spec['inputs'] and spec['metadata']['t'].get('optional'):
                bad=getattr(raw,name)(**dict(options,t=[]))
                self.assertEqual(bad.status,1,(group,name))
            output=np.full((8,8,8) if spec['metadata']['out_y']['rank']==3 else (8,8),99+3j,order='F')
            bad=getattr(raw,name)(**dict(options,n_out_t1=0),out=dict(out_y=output))
            self.assertEqual(bad.status,9,(group,name))
            np.testing.assert_array_equal(output,np.full(output.shape,99+3j))
            self.assertEqual(bad.outputs['out_t_used1'],4)

    def test_state_space_interpolation_and_initial_state(self):
        for group in GROUPS:
            raw=self.groups[group]
            for complex_input in (False,True):
                name=('lsim' if group=='signal_lsim' else 'dlsim')+'_ss_real'+('_complex_input' if complex_input else '')
                method=getattr(raw,name);u=np.array([[1.,2.],[2.,1.],[.5,1.],[1.,.25]])
                if complex_input:u=u*(1+.3j)
                options=dict(a=np.diag([-1.,-2.]) if group=='signal_lsim' else np.diag([.5,.8]),b=np.eye(2),c=np.eye(2),d=np.zeros((2,2)),
                    u=u,t=T,x0=np.array([.2,.4])*(1+.1j) if complex_input else [.2,.4],
                    n_out_t1=4,n_out_y1=4,n_out_y2=2,n_out_x1=4,n_out_x2=2,n_out_zf1=0,n_out_zf2=0) if group=='signal_dlsim' else dict(
                    a=np.diag([-1.,-2.]),b=np.eye(2),c=np.eye(2),d=np.zeros((2,2)),u=u,t=T,
                    x0=np.array([.2,.4])*(1+.1j) if complex_input else [.2,.4],n_out_t1=4,n_out_y1=4,n_out_y2=2,n_out_x1=4,n_out_x2=2)
                if group=='signal_dlsim':options['dt']=.25
                for interp in ((False,True) if group=='signal_lsim' else (None,)):
                    kw=dict(options)
                    if interp is not None:kw['interp']=interp
                    result=method(**kw);self.assertEqual(result.status,0)
                    # SciPy 1.15 dlsim stores real state even for complex systems.
                    # Use linear superposition of independent real references.
                    system=tuple(np.asarray(options[n],dtype=complex) for n in ('a','b','c','d'))
                    if group=='signal_lsim':_,y,x=signal.lsim(system,u,T,X0=options['x0'],interp=interp)
                    else:
                        real_system=tuple(v.real for v in system)
                        _,y,x=signal.dlsim((*real_system,.25),u.real,t=T,x0=np.real(options['x0']))
                        if complex_input:
                            _,yi,xi=signal.dlsim((*real_system,.25),u.imag,t=T,x0=np.imag(options['x0']))
                            y=y+1j*yi;x=x+1j*xi
                    np.testing.assert_allclose(cropped(result.outputs,'y'),y,rtol=4e-11,atol=4e-13)
                    np.testing.assert_allclose(cropped(result.outputs,'x'),x,rtol=4e-11,atol=4e-13)

    def test_resampled_rows_and_invalid_shapes(self):
        checked=0
        for case in self.cases():
            group,entry,options,pole,gain,amplitude,channels,sos=case
            if group!='signal_dlsim' or 'u' not in options:continue
            method=getattr(self.groups[group],entry['name'])
            result=method(**dict(options,t=[0.,.1,.4,.7]))
            self.assertEqual(result.status,0,entry['name'])
            np.testing.assert_allclose(cropped(result.outputs,'t'),np.linspace(0.,.7,3))
            self.assertEqual(cropped(result.outputs,'y').shape,(3,channels))
            self.assertEqual(method(**dict(options,dt=0.)).status,1)
            self.assertEqual(method(**dict(options,t=[0.,.1])).status,1)
            if sos:
                bad=options['sos'].copy();bad[(0,3,0) if bad.ndim==3 else (0,3)]=2
                self.assertEqual(method(**dict(options,sos=bad)).status,1)
            checked+=1
        self.assertEqual(checked,22)

    def test_independent_concurrent_overloads(self):
        cases=list(self.cases())
        def work(i):
            for case in cases[i::4]:self.check_case(case)
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(work,range(4)))

    def test_c_and_cpp_simulation_clients(self):
        header=(ROOT/'include/scifort_generated_signal_lsim.h').read_text(encoding='ascii')
        symbol='scifort_signal_lsim_lsim_ss_real'
        params=re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1]
        declarations=set()
        def call(**changes):
            args=[]
            for declaration in params.split(','):
                name=re.search(r'arg_(\w+)\s*$',declaration)[1]
                mapping=dict(a='a',b='b',c='c',d='d',u='u',t='t',x0='dummy',interp='1',has_interp='1',has_x0='0',
                    n_x01='0',n_u1='4',n_u2='1',n_t1='4',n_out_t1='4',n_out_y1='4',n_out_y2='1',
                    n_out_x1='4',n_out_x2='1',out_t='times',out_y='y',out_x='x',status='&status')
                if name in changes:args.append(changes[name])
                elif name in mapping:args.append(mapping[name])
                elif '*' in declaration:
                    declarations.add('int '+name+'=0;');args.append('&'+name)
                elif re.fullmatch(r'n_[abcd][12]',name):args.append('1')
                else:raise AssertionError(name)
            return symbol+'('+','.join(args)+');'
        calls=[call(),'if(status||fabs(y[6]-(1-exp(-.75)))>1e-12||y[7])return 1;',
               'y[0]=99;y[1]=3;',call(n_out_t1='0'),'if(status!=9||y[0]!=99||y[1]!=3)return 2;']
        text=['#include <math.h>','#include "scifort_generated_signal_lsim.h"',
            '#include "scifort_generated_signal_dlsim.h"','int main(void){int status;',
            'double a[1]={-1},b[1]={1},c[1]={1},d[1]={0},u[4]={1,1,1,1},t[4]={0,.25,.5,.75};',
            'double dummy[1]={0},times[4],y[8],x[8];',*sorted(declarations),*calls,'return 0;}']
        path=self.folder/'simulation_client.c';path.write_text('\n'.join(text)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            exe=self.folder/('simulation_'+compiler+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',path,self.path,'-lm','-o',exe])
            fixture.run([exe],env=self.environment)

    def test_native_simulation_regressions(self):
        stems=('signal_continuous_simulation','signal_discrete_simulation','signal_continuous_auto_time',
               'signal_continuous_mixed_zpk','signal_dlsim_sos','signal_dlsim_sos_public',
               'signal_dlsim_sos_bank','signal_dlsim_sos_bank_public')
        found=[]
        for stem in stems:
            path=ROOT/'test'/('test_'+stem+'.f90')
            self.assertTrue(path.is_file(),str(path));found.append(path)
        self.assertTrue(found)
        for path in found:
            text=path.read_text(encoding='ascii')
            use=('use scifort_kinds, only: dp\n    use scifort_signal_continuous_simulation\n'
                '    use scifort_signal_discrete_simulation\n    use scifort_signal_design\n'
                '    use scifort_signal_state_space\n    use scifort_signal_sos')
            text=re.sub(r'use scifort_signal, only : (?:[^\n]*&\n)*[^\n]*',use,text)
            target=self.folder/(path.stem+'_native.f90');target.write_text(text,encoding='ascii')
            exe=self.folder/(path.stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,target,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],env=self.environment)
