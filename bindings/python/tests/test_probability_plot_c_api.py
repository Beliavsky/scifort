# SPDX-License-Identifier: MIT
"""Named probability plots: numerical references, native transport and safe errors."""
import ctypes as C
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np
from scipy import stats

import test_core_probability_special as core
from scifort import _generated

ROOT=core.ROOT
X=np.array([.5,1.,1.7,2.8,4.4,6.3,8.9,12.4])
FAMILIES=['norm','logistic','expon','laplace','cauchy','tukeylambda',
          'weibull_min','t','loggamma','gamma']


class ProbabilityPlotTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Reuse the established checked/optimized DLL dependency-order harness.
        core.CoreProbabilitySpecialTests.setUpClass.__func__(cls)

    @staticmethod
    def plots(path):
        return _generated.Plots(C.CDLL(str(path)))

    def test_all_named_probplots_and_fits(self):
        for path,_,_ in self.builds:
            f=self.plots(path)
            for distribution,name in enumerate(FAMILIES,1):
                params=[.4,1.7] if distribution<=5 else [2.5,.4,1.7]
                wanted=stats.probplot(X[::-1],sparams=tuple(params),dist=name)
                result=f.probplot(X[::-1],params,distribution=distribution)
                self.assertEqual(result.status,0)
                for key,expected in zip(('quantiles','ordered'),wanted[0]):
                    np.testing.assert_allclose(result.outputs[key],expected,rtol=3e-8,atol=3e-9)
                for key,expected in zip(('slope','intercept','r'),wanted[1]):
                    np.testing.assert_allclose(result.outputs[key],expected,rtol=3e-8,atol=3e-9)
            r=f.probplot(X,[],fit=0)
            self.assertEqual(r.status,0)
            self.assertTrue(all(np.isnan(r.outputs[k]) for k in ('slope','intercept','r')))
            for x in ([1.],[],[2.,2.],[1.,np.nan],[1.,np.inf]):
                r=f.probplot(x,[])
                self.assertEqual(r.status,0)
                self.assertEqual(len(r.outputs['ordered']),len(x))
            r=f.probplot([],[],fit=0)
            self.assertEqual(r.outputs['r'],0.)
            r=f.probplot(X,[-1.],distribution=8)
            self.assertEqual(r.status,0)
            self.assertTrue(np.all(np.isnan(r.outputs['quantiles'])))

    def test_ppcc_and_normality_grids(self):
        for path,_,_ in self.builds:
            f=self.plots(path)
            for distribution,name in enumerate(FAMILIES[5:],6):
                lo,hi=(-.5,.5) if distribution==6 else (.5,3.)
                actual=f.ppcc_plot(X,lo,hi,distribution=distribution,g=9)
                wanted=stats.ppcc_plot(X,lo,hi,dist=name,N=9)
                self.assertEqual(actual.status,0);self.assertEqual(actual.outputs['n_used'],9)
                np.testing.assert_allclose(actual.outputs['grid'],wanted[0],rtol=2e-15,atol=2e-15)
                np.testing.assert_allclose(actual.outputs['correlations'],wanted[1],rtol=3e-8,atol=3e-9)
            for name,x in [('boxcox_normplot',X),('yeojohnson_normplot',X-3.)]:
                actual=getattr(f,name)(x,-1.,2.,g=9)
                wanted=getattr(stats,name)(x,-1.,2.,N=9)
                self.assertEqual(actual.status,0);self.assertEqual(actual.outputs['n_used'],9)
                np.testing.assert_allclose(actual.outputs['grid'],wanted[0],rtol=2e-15,atol=2e-15)
                np.testing.assert_allclose(actual.outputs['correlations'],wanted[1],rtol=3e-12,atol=3e-14)
                empty=getattr(f,name)([],np.nan,-np.inf)
                self.assertEqual(empty.status,0);self.assertEqual(empty.outputs['n_used'],0)
                self.assertTrue(all(np.all(np.isnan(empty.outputs[k])) for k in ('grid','correlations')))
                nonfinite=getattr(f,name)([1.,np.nan],-1.,2.,g=3)
                self.assertEqual(nonfinite.status,0)
                self.assertTrue(np.all(np.isnan(nonfinite.outputs['correlations'])))
                for x in ([],[1.],X):
                    actual=getattr(f,name)(x,-1.,2.,g=0)
                    self.assertEqual(actual.status,0);self.assertEqual(actual.outputs['n_used'],0)
                    self.assertEqual(actual.outputs['grid'].shape,(0,))
            empty=f.ppcc_plot([],-.5,.5,g=5)
            self.assertEqual(empty.status,0);self.assertEqual(empty.outputs['n_used'],5)
            np.testing.assert_equal(empty.outputs['correlations'],0.)
            single=f.ppcc_plot([1.],-.5,.5,g=5)
            self.assertEqual(single.status,0)
            self.assertTrue(np.all(np.isnan(single.outputs['correlations'])))

    def test_ppcc_search(self):
        for path,_,_ in self.builds:
            f=self.plots(path)
            for bracket in ([],[0.,1.],[-2.,0.,2.]):
                actual=f.ppcc_max(X,bracket)
                self.assertEqual(actual.status,0)
                self.assertTrue(np.isfinite(actual.outputs['shape']))
            # Compare objective quality: native and SciPy use different searches.
            shape=f.ppcc_max(X,[]).outputs['shape']
            scipy_shape=stats.ppcc_max(X)
            score=lambda shape: stats.probplot(X,dist='tukeylambda',sparams=(shape,))[1][2]
            self.assertLessEqual(abs(score(shape)-score(scipy_shape)),3e-10)

    def test_invalid_native_paths_return_status(self):
        for path,_,_ in self.builds:
            f=self.plots(path)
            for distribution,params,fit in [(0,[],1),(11,[],1),(1,[1.,2.,3.],1),
                                             (8,[],1),(8,[1.,2.,3.,4.],1),(1,[],2)]:
                self.assertEqual(f.probplot(X,params,distribution=distribution,fit=fit).status,2)
            for x,bracket,distribution in [([],[],6),([1.],[],6),([1.,1.],[],6),
                    ([1.,np.nan],[],6),([1.,np.inf],[],6),(X,[],1),(X,[],11),
                    (X,[1.],6),(X,[1.,0.],6),(X,[0.,1.,.5],6),
                    (X,[0.,np.inf],6),(X,[0.,1.,2.,3.],6)]:
                self.assertEqual(f.ppcc_max(x,bracket,distribution=distribution).status,2)
            for name in ('ppcc_plot','boxcox_normplot','yeojohnson_normplot'):
                for lo,hi in ((1.,0.),(1.,1.),(np.nan,1.),(0.,np.inf)):
                    self.assertEqual(getattr(f,name)(X,lo,hi,g=2).status,2)
            for x in ([0.,1.],[-1.,1.]):
                self.assertEqual(f.boxcox_normplot(x,-1.,1.).status,2)
            self.assertEqual(f.ppcc_plot(X,0.,1.,distribution=1).status,2)
            for g in (-1,1.5,True,2**31):
                with self.assertRaises((TypeError,ValueError)):f.ppcc_plot(X,0.,1.,g=g)

    def test_layouts_output_buffers_and_raw_c_guards(self):
        for path,_,_ in self.builds:
            f=self.plots(path)
            for x in (X[::-1],X.astype('>f8')):
                out={'quantiles':np.empty(8),'ordered':np.empty(8)}
                result=f.probplot(x,[],out=out)
                self.assertEqual(result.status,0)
                for k in out:self.assertIs(result.outputs[k],out[k])
            same=np.empty(8)
            for out in ({'quantiles':same,'ordered':same},
                        {'quantiles':np.empty(7)},{'ordered':X},
                        {'ordered':np.empty(8,dtype=np.float32)}):
                with self.assertRaises((TypeError,ValueError)):f.probplot(X,[],out=out)
            for x in (np.ones((2,2)),[1+1j],['x']):
                with self.assertRaises((TypeError,ValueError)):f.probplot(x,[])
            for name in ('ppcc_plot','boxcox_normplot','yeojohnson_normplot'):
                out={'grid':np.empty(3),'correlations':np.empty(3)}
                result=getattr(f,name)(X,-.5,.5,g=3,out=out)
                self.assertEqual(result.status,0)
                for k in out:self.assertIs(result.outputs[k],out[k])
            # Extent rejection precedes native calls and preserves caller memory.
            raw=f._functions['boxcox_normplot'];a=np.full(3,77.);b=np.full(3,88.)
            used=C.c_int(99);status=C.c_int(-1);ptr=lambda a:a.ctypes.data_as(C.c_void_p)
            raw(-1,3,ptr(X),-.5,.5,ptr(a),ptr(b),C.byref(used),C.byref(status))
            self.assertEqual(status.value,1);self.assertEqual(used.value,99)
            np.testing.assert_equal(a,77.);np.testing.assert_equal(b,88.)
            raw(0,0,ptr(X),np.nan,np.nan,ptr(a),ptr(b),C.byref(used),C.byref(status))
            self.assertEqual(status.value,0);self.assertEqual(used.value,0)

    def test_native_agreement_and_clients(self):
        for path,meta,_ in self.builds:
            env=os.environ.copy();env['PATH']=os.pathsep.join([str(path.parent),*meta['dll_directories'],env.get('PATH','')])
            libraries=[path]
            baseline=os.environ.get('SCIFORT_SPECIAL_BASELINE')
            if baseline:libraries.append(Path(baseline).resolve()/'scifort.dll')
            flags=['-O0','-g','-fcheck=all','-fbacktrace'] if '-fcheck=all' in meta['flags'] else ['-O3']
            with tempfile.TemporaryDirectory(dir=ROOT/'build') as directory:
                folder=Path(directory)
                for source in ('test/test_probability_plot_c_api.f90','test/test_probability_plot.f90',
                               'test/test_probability_plot_errors.f90'):
                    # These focused tests only need their actual public provider.
                    text=(ROOT/source).read_text(encoding='utf-8').replace('use scifort_stats, only :','use scifort_probability_plot, only :')
                    local=folder/Path(source).name;local.write_text(text,encoding='ascii')
                    exe=folder/(local.stem+'.exe')
                    core.run([meta['compiler_path'],*flags,'-I',path.parent,local,*libraries,'-o',exe])
                    core.run([exe],env=env)
                source=folder/'client.c';source.write_text(CLIENT,encoding='ascii')
                for compiler,std in [('gcc','c11'),('g++','c++17')]:
                    exe=folder/(compiler+'.exe')
                    core.run([compiler,'-std='+std,'-Wall','-Wextra','-Werror','-I',ROOT/'include',source,path,'-o',exe])
                    core.run([exe],env=env)


CLIENT='''#include "scifort.h"
int main(void) {
 double x[3]={1.,2.,4.},q[3],y[3],p[1]={0.},br[1]={0.},s,a,r,shape;
 int status,used;
 scifort_probplot_f64(3,0,x,p,1,1,q,y,&s,&a,&r,&status); if(status) return 1;
 scifort_ppcc_max_f64(3,0,x,br,6,&shape,&status); if(status) return 2;
 scifort_ppcc_plot_f64(3,3,x,-.5,.5,6,q,y,&used,&status); if(status||used!=3) return 3;
 scifort_boxcox_normplot_f64(3,3,x,-.5,.5,q,y,&used,&status); if(status||used!=3) return 4;
 scifort_yeojohnson_normplot_f64(3,3,x,-.5,.5,q,y,&used,&status); if(status||used!=3) return 5;
 scifort_ppcc_max_f64(0,0,x,br,6,&shape,&status); if(status!=2) return 6;
 scifort_probplot_f64(0,-1,x,p,1,1,q,y,&s,&a,&r,&status); if(status!=1) return 7;
 scifort_ppcc_max_f64(0,-1,x,br,6,&shape,&status); if(status!=1) return 8;
 scifort_ppcc_plot_f64(0,-1,x,0.,1.,6,q,y,&used,&status); if(status!=1) return 9;
 scifort_boxcox_normplot_f64(-1,0,x,0.,1.,q,y,&used,&status); if(status!=1) return 10;
 scifort_yeojohnson_normplot_f64(0,-1,x,0.,1.,q,y,&used,&status); if(status!=1) return 11;
 scifort_probplot_f64(0,0,x,p,1,1,q,y,&s,&a,&r,&status); if(status||r!=0.) return 12;
 scifort_ppcc_plot_f64(0,0,x,0.,1.,6,q,y,&used,&status); if(status||used) return 13;
 return 0;
}
'''

if __name__=='__main__':unittest.main()
