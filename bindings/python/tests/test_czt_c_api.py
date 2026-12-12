# SPDX-License-Identifier: MIT
"""Generated chirp-Z interfaces, ownership and multidimensional transport."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy import signal
from build_library import ROOT
from scifort import _generated
from scifort.signal import Signal
from scifort._czt import CZT_GROUPS
import test_quadrature_c_api as fixture


class CZTTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in CZT_GROUPS)
    build_label='czt-production'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in CZT_GROUPS}
        cls.api=Signal(cls.groups)

    def assert_transform(self,actual,expected):
        np.testing.assert_allclose(actual,expected,rtol=4e-11,atol=4e-12)

    def test_python_axes_layouts_and_optional_parameters(self):
        for x in (np.arange(24.).reshape(2,3,4),
                  np.arange(24.).reshape(2,3,4)*(1+.2j)):
            for xx in (x,x[...,::-1],x.astype(x.dtype.newbyteorder('>'))):
                for axis in range(-3,3):
                    for options in ({},{'m':7},{'m':5,'w':.98*np.exp(-.3j),'a':1.1+.1j}):
                        self.assert_transform(self.api.czt(xx,axis=axis,**options),
                            signal.czt(xx,axis=axis,**options))
                    for fn in (.7,[.2,.8]):
                        for endpoint in (None,False,True):
                            opts=dict(m=6,fs=2.5,endpoint=endpoint)
                            self.assert_transform(self.api.zoom_fft(xx,fn,axis=axis,**opts),
                                signal.zoom_fft(xx,fn,axis=axis,**dict(opts,endpoint=bool(endpoint))))
        for opts in ({},{'w':.9+.1j,'a':1.2+.3j}):
            self.assert_transform(self.api.czt_points(7,**opts),signal.czt_points(7,**opts))
        self.assert_transform(self.api.czt(np.empty((0,3)),m=4),np.empty((0,4),complex))

    def test_plan_reuse_rollback_and_lifetimes(self):
        x=np.arange(15.).reshape(3,5)
        for zoom in (False,True):
            create=self.api.prepare_zoom_fft if zoom else self.api.prepare_czt
            opts={'fn':[.2,.8],'fs':2.5,'endpoint':True} if zoom else {'w':.98*np.exp(-.3j),'a':1.1+.1j}
            with create(5,m=7,**opts) as plan:
                self.assertTrue(plan.is_valid)
                self.assertEqual((plan.input_length,plan.output_length),(5,7))
                ref=signal.zoom_fft(x,m=7,**opts) if zoom else signal.czt(x,m=7,**opts)
                self.assert_transform(plan(x),ref)
                if zoom:self.assert_transform(plan.frequencies(),np.linspace(.2,.8,7))
                else:self.assert_transform(plan.points(),signal.czt_points(7,**opts))
                with self.assertRaises(ValueError):
                    if zoom:plan.initialize(5,[np.nan,1.],m=7)
                    else:plan.initialize(5,m=7,w=0.)
                self.assert_transform(plan(x),ref)
                self.assertEqual((plan.input_length,plan.output_length),(5,7))
                with self.assertRaises(ValueError):plan(np.ones(4))
                with ThreadPoolExecutor(max_workers=4) as pool:
                    for actual in pool.map(plan,[x]*12):self.assert_transform(actual,ref)
            self.assertTrue(plan.closed)
            self.assertFalse(plan.is_valid)
            plan.close()
            with self.assertRaises((ValueError,RuntimeError)):plan(x)
        with self.api.prepare_zoom_fft(5,.8) as plan:
            self.assert_transform(plan(np.arange(5.)),signal.zoom_fft(np.arange(5.),.8))

    def test_all_fixed_rank_entries(self):
        raw=self.groups['signal_czt']
        entries=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_czt.json').read_text())['entries']
        seen=set()
        with self.api.prepare_czt(5,m=7) as czt, self.api.prepare_zoom_fft(5,[.2,.8],m=7) as zoom:
            for entry in entries:
                name=entry['name'];kw={};plan=zoom if name.startswith('zoom_plan_') else czt
                if '_plan_' in name:kw['plan']=plan._handle
                if 'initialize' in name:
                    kw.update(n=5,m=7)
                    if name.startswith('zoom'):kw['fn']=.8 if name.endswith('_scalar') else [.2,.8]
                elif name.endswith(('is_valid','input_length','output_length')):pass
                elif name.endswith('frequencies') or name in ('czt_points','czt_plan_points'):
                    kw['n_value1']=7
                    if name=='czt_points':kw['m']=7
                else:
                    if name.startswith('zoom_plan_'):zoom.initialize(5,[.2,.8],m=7)
                    x=np.arange(5.)
                    if 'complex' in name:x=x*(1+.2j)
                    if name.endswith('_2d'):x=np.column_stack((x,x/2));kw.update(axis=1,n_value2=2)
                    kw.update(x=x,n_value1=7)
                    if '_plan_' not in name:
                        kw['m']=7
                        if name.startswith('zoom_fft'):kw['fn']=.8 if name.endswith('_scalar') else [.2,.8]
                r=getattr(raw,name)(**kw)
                self.assertEqual(r.status,0,(name,r.status));seen.add(name)
                if 'x' in kw:
                    if name.startswith('zoom'):
                        fn=.8 if name.endswith('_scalar') else [.2,.8]
                        expected=signal.zoom_fft(kw['x'],fn,m=7,axis=0)
                    else:expected=signal.czt(kw['x'],m=7,axis=0)
                    self.assert_transform(r.outputs['value'],expected)
        self.assertEqual(len(seen),26)

    def test_all_nd_entries_ranks_one_to_fifteen(self):
        raw=self.groups['signal_czt_nd']
        entries=json.loads((ROOT/'bindings/cabi_config/forwarding/signal_czt_nd.json').read_text())['entries']
        with self.api.prepare_czt(3,m=5) as czt, self.api.prepare_zoom_fft(3,[.2,.8],m=5) as zoom:
            for rank in range(1,16):
                shape=[1]*rank;shape[-1]=3
                if rank>1:shape[0]=2
                outshape=shape.copy();outshape[-1]=5
                for entry in entries:
                    name=entry['name'];x=np.arange(np.prod(shape),dtype=float).reshape(shape)
                    if 'complex' in name:x=x*(1+.2j)
                    kw=dict(x=x.reshape(-1,order='F'),x_shape=np.array(shape,np.intc),
                        y_shape=np.array(outshape,np.intc),n_y=int(np.prod(outshape)),axis=-1)
                    if '_plan_' in name:kw['plan']=(zoom if name.startswith('zoom') else czt)._handle
                    else:
                        kw['m']=5
                        if name.startswith('zoom'):kw['fn']=.8 if name.endswith('_scalar') else [.2,.8]
                    r=getattr(raw,name)(**kw);self.assertEqual(r.status,0,(rank,name,r.status))
                    expected=(signal.zoom_fft(x,.8 if name.endswith('_scalar') else [.2,.8],m=5)
                        if name.startswith('zoom') else signal.czt(x,m=5))
                    self.assert_transform(r.outputs['y'].reshape(outshape,order='F'),expected)

    def test_invalid_shapes_parameters_and_handles(self):
        for action in (lambda:self.api.czt([],m=3),lambda:self.api.czt([1.,np.nan]),
                       lambda:self.api.czt([1.,2.],w=0.),lambda:self.api.czt([1.,2.],axis=2),
                       lambda:self.api.zoom_fft([1.,2.],[1.,2.,3.]),
                       lambda:self.api.zoom_fft([1.,2.],[0.,1.],fs=0.),
                       lambda:self.api.prepare_czt(0),lambda:self.api.czt_points(0),
                       lambda:self.api.czt([1.],m=2000001),
                       lambda:self.api.prepare_czt(2000001),
                       lambda:self.api.czt_points(2000001),
                       lambda:self.api.zoom_fft([1.],None)):
            with self.assertRaises((ValueError,TypeError)):action()
        raw=self.groups['signal_czt']
        self.assertEqual(raw.czt_real(x=[1.,2.],m=3,n_value1=2).status,9)
        self.assertEqual(raw.zoom_fft_real(x=[1.,2.],fn=[0.],n_value1=2).status,9)
        nd=self.groups['signal_czt_nd']
        options=dict(x=[1.,2.],x_shape=np.array([2],np.intc),
            y_shape=np.array([3],np.intc),m=3,n_y=3)
        for changes in (dict(x_shape=np.array([3],np.intc)),
                        dict(y_shape=np.array([4],np.intc)),dict(axis=0),
                        dict(axis=2),dict(m=2)):
            self.assertNotEqual(nd.czt_into_real(**dict(options,**changes)).status,0)
        with self.api.prepare_czt(2) as plan:
            with self.assertRaises((TypeError,ValueError)):
                raw.zoom_plan_input_length(plan=plan._handle)
            other=Signal(self.groups)
            with self.assertRaises(ValueError):other._czt_transform([1.,2.],plan=plan)

    def test_independent_plan_concurrency(self):
        def transform(k):
            with self.api.prepare_czt(5,m=7,a=1+.01j*k) as plan:
                return plan(np.arange(5.)),signal.czt(np.arange(5.),m=7,a=1+.01j*k)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for actual,expected in pool.map(transform,range(12)):self.assert_transform(actual,expected)

    def test_native_programs(self):
        for name in ('test_signal_czt','test_signal_czt_plans','test_signal_czt_nd'):
            text=(ROOT/'test'/(name+'.f90')).read_text()
            lines=text.splitlines();rewritten=[];skip=False
            for line in lines:
                if skip:
                    skip=line.rstrip().endswith('&')
                    continue
                if re.match(r'\s*use scifort_signal\s*,',line,re.I):
                    skip=line.rstrip().endswith('&')
                    rewritten+=['    use scifort_signal_czt','    use scifort_signal_czt_nd']
                    if 'use scifort_kinds' not in text:rewritten+=['    use scifort_kinds, only: dp']
                else:rewritten.append(line)
            text='\n'.join(rewritten)+'\n'
            source=self.folder/(name+'.f90');source.write_text(text,encoding='ascii')
            exe=self.folder/(name+'.exe')
            fixture.run([self.compiler,*self.flags,'-I',self.folder,source,self.path,'-o',exe],cwd=self.folder)
            output=fixture.run([exe],cwd=self.folder,env=self.environment)
            self.assertIn('PASS',output)

    def test_strict_c_and_cpp_clients(self):
        headers='\n'.join((ROOT/'include'/('scifort_generated_'+g+'.h')).read_text() for g in CZT_GROUPS)
        def call(symbol,values):
            params=re.search(r'void '+symbol+r'\(([^;]+)\);',headers)[1]
            return symbol+'('+','.join(values[re.search(r'arg_(\w+)\s*$',p)[1]] for p in params.split(','))+');'
        create=call('scifort_czt_create_plan',dict(handle='&plan',status='&status'))
        init=call('scifort_signal_czt_czt_plan_initialize',dict(self='plan',n='3',has_m='1',m='3',
            has_w='0',w='pair',has_a='0',a='pair',status='&status'))
        transform=call('scifort_signal_czt_czt_plan_transform_real',dict(self='plan',n_x1='3',
            n_value1='3',x='x',value='y',status='&status'))
        nd=call('scifort_signal_czt_nd_czt_plan_into_real',dict(plan='plan',n_x='3',n_y='3',
            rank='1',x_shape='shape',y_shape='shape',x='x',y='y',has_axis='0',axis='0',status='&status'))
        invalid=call('scifort_signal_czt_nd_czt_into_real',dict(n_x='3',n_y='3',rank='1',
            x_shape='shape',y_shape='shape',x='x',y='y',has_m='1',m='3',
            has_w='1',w='zero',has_a='0',a='pair',has_axis='0',axis='0',status='&status'))
        destroy=call('scifort_czt_destroy_plan',dict(handle='&plan',status='&status'))
        text='\n'.join('#include "scifort_generated_'+g+'.h"' for g in CZT_GROUPS)
        text+='\n#include <math.h>\nint main(void) { void *plan=0; int status=0; '
        text+='int shape[1]={3}; double pair[2]={1,0},zero[2]={0,0},x[3]={1,2,3},y[6]={0};\n'
        text+='\n'.join((create,'if(status) return 1;',init,'if(status) return 2;',transform,
            'if(status || fabs(y[0]-6)>1e-11 || fabs(y[1])>1e-11) return 3;',nd,
            'if(status || fabs(y[0]-6)>1e-11) return 4;',
            'for(int i=0;i<6;i++) y[i]=123;',invalid,
            'if(status==0) return 5;\nfor(int i=0;i<6;i++) {if(y[i]!=123) return 6;}',destroy,
            'return status; }'))
        for compiler,suffix,standard in (('gcc','c','c11'),('g++','cpp','c++11')):
            self.assertIsNotNone(shutil.which(compiler))
            source=self.folder/('czt_client.'+suffix);source.write_text(text,encoding='ascii')
            exe=self.folder/('czt_client_'+suffix+'.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
            fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
