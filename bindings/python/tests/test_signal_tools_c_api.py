# SPDX-License-Identifier: MIT
"""Generated control/peak/waveform interfaces and Python conventions."""
import json,re,shutil,unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import signal
from scifort import _generated, PolePlacementResult
from scifort.signal import Signal
from scifort._signal_tools import SIGNAL_TOOL_GROUPS,_result
from build_library import ROOT
import test_quadrature_c_api as fixture

GROUPS=SIGNAL_TOOL_GROUPS
T=np.linspace(0,1,11)
X=np.array([0.,1.,0.,2.,0.,1.,0.])


class SignalToolTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple('src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label='signal-tools-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.api=Signal(cls.groups)

    def capacities(self,group,name,n=32):
        spec=self.groups[group]._specs[name]
        return {d:n for d in spec.get('output_dimensions',{})}

    def cases(self):
        for group in GROUPS:
            recipe=json.loads((ROOT/'bindings/cabi_config/forwarding'/(group+'.json')).read_text())
            for entry in recipe['entries']:
                name=entry['name'];kw={}
                if group=='signal_place_poles':
                    kw=dict(a=[[0.,1.],[-2.,-3.]],b=[[0.],[1.]],poles=[-4.,-5.] if name.endswith('_real') else [-2.+1j,-2.-1j])
                elif group=='signal_place_poles_mimo':
                    kw=dict(a=[[0.,1.,0.],[0.,0.,1.],[-1.,-2.,-3.]],b=[[0.,0.],[0.,1.],[1.,0.]],
                        poles=np.array([-4.,-5.,-6.],complex),method='YT',target_rtol=1e-3,max_iterations=30)
                elif group=='signal_partial_fraction':
                    if name.startswith(('invres_','invresz_')):
                        digital=name.startswith('invresz');kw=dict(r=np.array([2.,-1.],complex),
                            p=np.array([.2,.5] if digital else [-1.,-2.],complex),
                            k=[.1,.2] if name.endswith('real_direct') else np.array([.1+.2j]))
                    else:
                        digital=name.startswith('residuez');kw=dict(b=[.2,.1] if digital else [1.,3.],a=[1.,-.7,.1] if digital else [1.,3.,2.])
                        if name.endswith('_complex'):kw={n:np.asarray(v,dtype=complex) for n,v in kw.items()}
                elif group=='signal_unique_roots':kw=dict(p=[1.,1.0001,2.] if name.endswith('_real') else [1.+1j,1.0001+1j,2.+.2j])
                elif group=='signal_peaks':
                    kw=dict(x=X.copy())
                    if name=='find_peaks':kw.update({n:True for n in ('height_open','threshold_open','prominence_open','width_open','plateau_size_open')})
                    else:kw['peaks']=np.array([2,4,6],np.intc)
                elif group=='signal_waveforms':
                    if name=='gausspulse_cutoff':kw=dict(fc=2.,bw=.5,bwr=-6.,tpr=-60.)
                    else:
                        kw=dict(t=T.copy())
                        if name.startswith('chirp'):kw.update(f0=2.,t1=1.,f1=5.,phi=13.,method='quadratic',vertex_zero=False)
                        elif name=='sweep_poly':kw.update(poly=[2.,1.],phi=13.)
                        else:kw.update(fc=2.,bw=.5,bwr=-6.)
                elif group=='signal_periodic':
                    if name=='unit_impulse_1d':kw=dict(n=7,idx=3)
                    elif name=='unit_impulse_2d':kw=dict(shape=np.array([3,4],np.intc),idx=np.array([2,3],np.intc))
                    else:
                        key='width' if name.startswith('sawtooth') else 'duty'
                        kw=dict(t=T.copy(),**{key:np.linspace(.1,.9,T.size) if name.endswith('_array') else .3})
                caps=self.capacities(group,name)
                if group=='signal_waveforms' and name!='gausspulse_cutoff':caps={d:T.size for d in caps}
                if group=='signal_periodic':
                    if name=='unit_impulse_1d':caps=dict(n_value1=7)
                    elif name=='unit_impulse_2d':caps=dict(n_value1=3,n_value2=4)
                    else:caps={d:T.size for d in caps}
                kw.update(caps)
                yield group,entry,kw

    def check_case(self,case):
        group,entry,kw=case;name=entry['name'];r=getattr(self.groups[group],name)(**kw)
        self.assertEqual(r.status,0,(group,name,r.status));out=r.outputs
        if group.startswith('signal_place_poles'):
            k=_result(out,'out_gain_matrix') if group=='signal_place_poles' else _result(out,'gain')
            np.testing.assert_allclose(np.sort_complex(np.linalg.eigvals(np.asarray(kw['a'])-np.asarray(kw['b'])@k)),
                np.sort_complex(kw['poles']),rtol=3e-9,atol=3e-10)
        elif group=='signal_partial_fraction':
            if name.startswith(('invres_','invresz_')):
                ref=getattr(signal,'invresz' if name.startswith('invresz') else 'invres')(kw['r'],kw['p'],kw['k'])
                for n,value in zip(('b','a'),ref):np.testing.assert_allclose(_result(out,'out_'+n),value,rtol=3e-10,atol=4e-12)
            else:
                ref=getattr(signal,'residuez' if name.startswith('residuez') else 'residue')(kw['b'],kw['a'])
                for n,value in zip(('residues','poles','direct'),ref):np.testing.assert_allclose(_result(out,'out_'+n),value,rtol=3e-9,atol=3e-11)
        elif group=='signal_unique_roots':
            roots,multiplicities=signal.unique_roots(kw['p'],rtype='min')
            np.testing.assert_allclose(_result(out,'roots'),roots,rtol=2e-12)
            np.testing.assert_array_equal(_result(out,'multiplicities'),multiplicities)
        elif group=='signal_peaks':
            if name=='find_peaks':
                peaks,props=signal.find_peaks(X,height=(None,None),threshold=(None,None),prominence=(None,None),width=(None,None),plateau_size=(None,None))
                np.testing.assert_array_equal(_result(out,'out_peaks')-1,peaks)
                for n,value in props.items():
                    actual=_result(out,'out_'+n)
                    if n in ('left_bases','right_bases','left_ips','right_ips','left_edges','right_edges'):actual=actual-1
                    np.testing.assert_allclose(actual,value,rtol=3e-11,atol=3e-13)
            elif name=='peak_prominences':
                values=signal.peak_prominences(X,kw['peaks']-1)
                for n,value in zip(('prominences','left_bases','right_bases'),values):
                    actual=_result(out,n)-(0 if n=='prominences' else 1);np.testing.assert_allclose(actual,value)
            else:
                values=signal.peak_widths(X,kw['peaks']-1)
                for n,value in zip(('widths','width_heights','left_ips','right_ips'),values):
                    actual=_result(out,n)-(1 if n.endswith('_ips') else 0);np.testing.assert_allclose(actual,value)
        elif group=='signal_waveforms':
            if name.startswith('chirp'):
                phase=signal.chirp(T,2.,1.,5.,method='quadratic',phi=13.,vertex_zero=False)
                if name=='chirp_complex':phase=phase+1j*signal.chirp(T,2.,1.,5.,method='quadratic',phi=-77.,vertex_zero=False)
                np.testing.assert_allclose(out['value'],phase,rtol=3e-11,atol=3e-13)
            elif name=='sweep_poly':np.testing.assert_allclose(out['value'],signal.sweep_poly(T,[2.,1.],phi=13.),atol=3e-13)
            elif name=='gausspulse':
                values=signal.gausspulse(T,fc=2.,bw=.5,bwr=-6.,retquad=True,retenv=True)
                for n,value in zip(('value','quadrature','envelope'),values):np.testing.assert_allclose(out[n],value,rtol=3e-11,atol=3e-13)
            else:self.assertAlmostEqual(out['value'],signal.gausspulse('cutoff',fc=2.,bw=.5,bwr=-6.,tpr=-60.),places=12)
        else:
            if name.startswith('unit_impulse'):
                value=np.zeros(7 if name.endswith('1d') else (3,4));value[2 if name.endswith('1d') else (1,2)]=1
            else:
                key='width' if name.startswith('sawtooth') else 'duty';method=signal.sawtooth if key=='width' else signal.square
                value=method(T,**{key:kw[key]})
            np.testing.assert_allclose(out['value'],value,atol=3e-13)
        return r

    def test_all_twenty_seven_native_entry_points(self):
        count=0
        for case in self.cases():
            with self.subTest(group=case[0],method=case[1]['name']):self.check_case(case);count+=1
        self.assertEqual(count,27)

    def test_all_python_conveniences(self):
        api=self.api
        k=api.place_poles([[0.,1.],[-2.,-3.]],[[0.],[1.]],[-4.,-5.]);self.assertIsInstance(k,PolePlacementResult);np.testing.assert_allclose(k.gain_matrix,[[18.,6.]])
        for forward,inverse in ((api.residue,api.invres),(api.residuez,api.invresz)):
            b,a=([1.,3.],[1.,3.,2.]) if forward.__name__=='residue' else ([.2,.1],[1.,-.7,.1])
            r,p,direct=forward(b,a);rb,ra=inverse(r,p,direct);np.testing.assert_allclose(rb,b);np.testing.assert_allclose(ra,a)
        np.testing.assert_allclose(api.unique_roots([1.,1.0001,2.])[0],[1.,2.])
        for method in ('linear','quadratic','logarithmic','hyperbolic'):
            np.testing.assert_allclose(api.chirp(T,2.,1.,5.,method=method),signal.chirp(T,2.,1.,5.,method=method),atol=4e-12)
        np.testing.assert_allclose(np.abs(api.chirp_complex(T,2.,1.,5.)),1.,atol=3e-13)
        np.testing.assert_allclose(api.sweep_poly(T,[2.,1.]),signal.sweep_poly(T,[2.,1.]),atol=3e-13)
        for a,b in zip(api.gausspulse(T,fc=2.,retquad=True,retenv=True),signal.gausspulse(T,fc=2.,retquad=True,retenv=True)):
            np.testing.assert_allclose(a,b,atol=3e-13)
        self.assertAlmostEqual(api.gausspulse_cutoff(fc=2.),signal.gausspulse('cutoff',fc=2.),places=12)
        np.testing.assert_allclose(api.sawtooth(T),signal.sawtooth(T),atol=3e-13)
        np.testing.assert_allclose(api.square(T,.3),signal.square(T,.3),atol=3e-13)
        np.testing.assert_array_equal(api.unit_impulse((3,4),'mid'),signal.unit_impulse((3,4),'mid'))
        peaks,props=api.find_peaks(X,prominence=(None,None),width=(None,None),plateau_size=(None,None))
        p,reference=signal.find_peaks(X,prominence=(None,None),width=(None,None),plateau_size=(None,None))
        np.testing.assert_array_equal(peaks,p)
        for n,value in reference.items():np.testing.assert_allclose(props[n],value)
        for a,b in zip(api.peak_prominences(X,peaks),signal.peak_prominences(X,peaks)):np.testing.assert_allclose(a,b)
        for a,b in zip(api.peak_widths(X,peaks),signal.peak_widths(X,peaks)):np.testing.assert_allclose(a,b)

    def test_dynamic_peak_bounds_and_precomputed_data(self):
        api=self.api;x=np.array([0.,1.,1.,0.,3.,0.,2.,2.,0.,1.,0.])
        filters=dict(height=(np.zeros(x.size),np.full(x.size,4.)),threshold=(np.zeros(x.size),np.full(x.size,4.)),
            prominence=(np.zeros(x.size),np.full(x.size,4.)),width=(np.zeros(x.size),np.full(x.size,10.)),
            plateau_size=(np.ones(x.size),np.full(x.size,4.)))
        p,props=api.find_peaks(x,**filters);rp,rprops=signal.find_peaks(x,**filters)
        np.testing.assert_array_equal(p,rp)
        for n,value in rprops.items():np.testing.assert_allclose(props[n],value)
        prominence=api.peak_prominences(x,p)
        for a,b in zip(api.peak_widths(x,p,prominence_data=prominence),signal.peak_widths(x,p,prominence_data=prominence)):
            np.testing.assert_allclose(a,b)
        for name in filters:
            f={name:(None,None)};p,props=api.find_peaks(x,**f);rp,rprops=signal.find_peaks(x,**f)
            np.testing.assert_array_equal(p,rp);self.assertEqual(set(props),set(rprops))
        np.testing.assert_array_equal(api.find_peaks([])[0],[])
        with self.assertRaises(ValueError):api.find_peaks(x,height=np.zeros(2))
        with self.assertRaises(ValueError):api.find_peaks([0.,np.nan,0.])

    def test_failures_capacities_empty_arrays_and_layouts(self):
        for case in self.cases():
            group,entry,options=case;raw=self.groups[group];name=entry['name'];spec=raw._specs[name]
            if 'n_out_peaks1' in spec.get('output_dimensions',{}):
                self.assertEqual(getattr(raw,name)(**dict(options,n_out_peaks1=0)).status,9)
            for arg in spec['inputs']:
                value=options.get(arg)
                if isinstance(value,np.ndarray) and value.dtype.kind in 'fc' and value.ndim==1:
                    padded=np.repeat(value,2)[::2];self.assertFalse(padded.flags.c_contiguous if padded.size>1 else False)
                    self.assertEqual(getattr(raw,name)(**dict(options,**{arg:padded})).status,0)
        self.assertEqual(self.groups['signal_place_poles'].place_poles_real(a=[[1.]],b=[[0.]],poles=[-1.],**self.capacities('signal_place_poles','place_poles_real')).status,2)
        for group,prefix in (('signal_unique_roots','unique_roots_real'),('signal_partial_fraction','invres_complex')):
            options=dict(p=[]) if group=='signal_unique_roots' else dict(r=np.array([],complex),p=np.array([],complex))
            result=getattr(self.groups[group],prefix)(**options,**self.capacities(group,prefix))
            self.assertEqual(result.status,0)
        np.testing.assert_array_equal(self.api.sweep_poly([],[]),[])
        np.testing.assert_array_equal(self.api.unit_impulse(0),[])
        with self.assertRaises(ValueError):self.api.unit_impulse(3,idx=3)

    def test_low_level_dimensions_and_repeated_poles(self):
        raw=self.groups['signal_place_poles_mimo'];name='place_poles_mimo_nullspace'
        options=dict(method='YT',target_rtol=1e-3,max_iterations=30,**self.capacities('signal_place_poles_mimo',name))
        result=getattr(raw,name)(a=[[0.]],b=[[1.]],poles=np.array([-2.],complex),**options)
        self.assertEqual(result.status,0);np.testing.assert_allclose(_result(result.outputs,'gain'),[[2.]])
        try:result=getattr(raw,name)(a=np.empty((0,0)),b=np.empty((0,1)),poles=np.array([],complex),**options)
        except ValueError:pass
        else:self.assertEqual(result.status,9)
        for digital in (False,True):
            forward=self.api.residuez if digital else self.api.residue
            inverse=self.api.invresz if digital else self.api.invres
            p=.5 if digital else -1.
            denominator=np.array([1.,-2*p,p*p]);numerator=np.array([1.])
            r,poles,direct=forward(numerator,denominator)
            # Multiple polynomial roots have square-root-epsilon conditioning.
            # Preserve the native solver's documented regime instead of imposing
            # the simple-root tolerance on the unchanged numerical algorithm.
            repeated_rtol=8*np.sqrt(np.finfo(float).eps)
            np.testing.assert_allclose(poles,p,rtol=repeated_rtol,atol=repeated_rtol)
            b,a=inverse(r,poles,direct)
            for z in (.1+.4j,.7+.9j,2.+.3j):
                if digital:
                    actual=np.polynomial.polynomial.polyval(z,b)/np.polynomial.polynomial.polyval(z,a)
                    reference=np.polynomial.polynomial.polyval(z,numerator)/np.polynomial.polynomial.polyval(z,denominator)
                else:actual=np.polyval(b,z)/np.polyval(a,z);reference=np.polyval(numerator,z)/np.polyval(denominator,z)
                np.testing.assert_allclose(actual,reference,rtol=repeated_rtol,atol=2e-12)

    def test_concurrent_independent_calls(self):
        cases=list(self.cases())
        with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(self.check_case,cases))

    def test_c_and_cpp_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in GROUPS)
        declarations=set()
        def call(symbol,changes=None):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1];args=[]
            for declaration in params.split(','):
                name=re.search(r'arg_(\w+)\s*$',declaration)[1]
                mapping=dict(status='&status',x='signal',n_x1='7',t='times',n_t1='11',value='wave',n_value1='11',
                    f0='2',t1='1',f1='5',method='0',phi='0',vertex_zero='0')
                if changes and name in changes:args.append(changes[name])
                elif name in mapping:args.append(mapping[name])
                elif re.match(r'has_.*_samples$',name):args.append('1')
                elif name.endswith('_samples'):args.append('lower' if '_min_' in name else 'upper')
                elif re.match(r'n_.*_samples1$',name):args.append('7')
                elif name.startswith('has_'):args.append('0')
                elif name.startswith('n_out_'):args.append('7')
                elif '*' in declaration:
                    if name.endswith('_used1'):
                        declarations.add('int '+name+'=0;');args.append('&'+name)
                    else:
                        ctype='int' if re.search(r'\bint\b',declaration) else 'double'
                        declarations.add(ctype+' '+name+'[7];');args.append(name)
                else:args.append('0')
            return symbol+'('+','.join(args)+');'
        operations=[call('scifort_signal_waveforms_chirp'),'if(status||fabs(wave[10]+1)>1e-12)return 1;',
            call('scifort_signal_peaks_find_peaks'),'if(status||out_peaks_used1!=3||out_peaks[1]!=4)return 2;',
            call('scifort_signal_peaks_find_peaks',dict(n_out_peaks1='0')),'if(status!=9)return 3;']
        text=['#include <math.h>',*['#include "scifort_generated_'+g+'.h"' for g in GROUPS],
            'int main(void){int status;double signal[7]={0,1,0,2,0,1,0};',
            'double times[11]={0,.1,.2,.3,.4,.5,.6,.7,.8,.9,1},wave[11];',
            'double lower[7]={0,0,0,0,0,0,0},upper[7]={100,100,100,100,100,100,100};',
            *sorted(declarations),*operations,'return 0;}']
        path=self.folder/'signal_tools_client.c';path.write_text('\n'.join(text)+'\n',encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            exe=self.folder/('signal_tools_'+compiler+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',path,self.path,'-lm','-o',exe])
            fixture.run([exe],env=self.environment)

    def test_native_regressions(self):
        stems=('signal_place_poles','signal_place_poles_mimo','signal_place_poles_iterative','signal_partial_fraction',
               'signal_peaks','signal_peaks_open_intervals','signal_peaks_dynamic_bounds','signal_waveforms','signal_periodic')
        for stem in stems:
            path=ROOT/'test'/('test_'+stem+'.f90');self.assertTrue(path.is_file())
            text=path.read_text(encoding='ascii')
            use='\n    '.join('use scifort_'+g for g in GROUPS)
            use='use scifort_kinds,only:dp\n    '+use
            text=re.sub(r'use scifort_signal, only : (?:[^\n]*&\n)*[^\n]*',use,text)
            text=re.sub(r'^\s*use scifort_signal\s*$',use,text,flags=re.M)
            target=self.folder/(stem+'_native.f90');target.write_text(text,encoding='ascii')
            exe=self.folder/(stem+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,target,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],env=self.environment)
