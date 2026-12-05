# SPDX-License-Identifier: MIT
"""QMC native/C/Python agreement, independent references and explicit-state safety."""
import ctypes as C
from fractions import Fraction
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import types
import unittest

import numpy as np
from scipy.stats import qmc
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from build_library import build
from scifort import _generated
from scifort.random import RandomState
from scifort._runtime import StateBuffer

ROOT = Path(__file__).resolve().parents[3]
SAMPLE = np.array([[.1,.2],[.4,.8],[.7,.3],[.9,.6]])


def run(command, **kwargs):
    result = subprocess.run([str(x) for x in command],capture_output=True,text=True,**kwargs)
    if result.returncode:
        raise AssertionError(f'{command}\n{result.stdout}\n{result.stderr}')
    return result.stdout


def radical_inverse(index, base):
    value, place = Fraction(0), Fraction(1,base)
    while index:
        index, digit = divmod(index,base)
        value += digit*place
        place /= base
    return float(value)


class QMCTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        checked = os.environ.get('SCIFORT_QMC_CHECKED','1') != '0'
        baseline = os.environ.get('SCIFORT_QMC_BASELINE')
        if not shutil.which(os.environ.get('FC','gfortran')):
            raise unittest.SkipTest('Fortran compiler required')
        cls.handles = []
        if baseline:
            if os.name != 'nt':
                raise unittest.SkipTest('focused DLL baseline mode requires Windows')
            base = Path(baseline).resolve()
            meta = json.loads((base/'build.json').read_text())
            checked = '-fcheck=all' in meta['flags']
            cls.compiler = meta['compiler_path']
            cls.folder = ROOT/'build'/('qmc-checked' if checked else 'qmc-optimized')
            cls.folder.mkdir(exist_ok=True)
            cls.flags = ['-O0','-g','-fcheck=all','-fbacktrace','-ftrapv'] if checked else ['-O3']
            cls.flags += ['-std=f2018','-fimplicit-none','-Werror=implicit-interface']
            cls.path = cls.folder/'qmc.dll'
            sources = ['src/stats/qmc_sobol_data.f90','src/stats/qmc_lloyd.f90',
                       'src/stats/qmc.f90','src/c_api/rng_bridge.f90',
                       'src/c_api/qmc_bridge.f90','src/c_api/generated/qmc_generated.f90',
                       'src/c_api/qmc_engine_bridge.f90','src/c_api/generated/qmc_engine_generated.f90',
                       'src/c_api/qmc_sampler_bridge.f90','src/c_api/generated/qmc_sampler_generated.f90']
            run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',base,'-J',cls.folder,
                 *[ROOT/s for s in sources],base/'scifort.dll','-o',cls.path],cwd=cls.folder)
            cls.links = [cls.path,base/'scifort.dll']
            cls.includes = [cls.folder,base]
            cls.directories = [cls.folder,base,*map(Path,meta['dll_directories'])]
        else:
            cls.path,meta = build(os.environ.get('FC','gfortran'),checked=checked)
            cls.compiler = meta['compiler_path']
            cls.flags = [f for f in meta['flags'] if f not in ('-shared','-fPIC')]
            cls.folder = cls.path.parent/'qmc-test-clients'
            cls.folder.mkdir(exist_ok=True)
            cls.links,cls.includes = [cls.path],[cls.path.parent,cls.folder]
            cls.directories = [cls.path.parent,*map(Path,meta['dll_directories'])]
        if os.name == 'nt':
            cls.handles = [os.add_dll_directory(str(p)) for p in cls.directories]
        cls.addClassCleanup(lambda: [h.close() for h in cls.handles])
        cls.library = C.CDLL(str(cls.path))
        group = _generated.Qmc if hasattr(_generated,'Qmc') else None
        focused = os.environ.get('SCIFORT_QMC_PYTHON')
        if focused:
            spec = importlib.util.spec_from_file_location('scifort._focused_qmc',focused)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            group = module.Qmc
            if hasattr(_generated,'Qmc'):
                assert _generated.Qmc._specs == group._specs
        if group is None:
            raise RuntimeError('regenerate the reviewed Python QMC interface')
        cls.api = group(cls.library)
        cls.engines = (module if focused else _generated).Qmc_engine(cls.library)
        cls.samplers = (module if focused else _generated).Qmc_sampler(cls.library)
        cls.owner = types.SimpleNamespace(_library=cls.library)
        cls.environment = dict(os.environ,PATH=os.pathsep.join(map(str,cls.directories))+
                               os.pathsep+os.environ.get('PATH',''))

    def stream(self, seed=12345):
        return RandomState(self.owner,seed)

    def sampler_owner(self):
        return types.SimpleNamespace(qmc_sampler=self.samplers)

    def test_multinomial_reference_replay_and_exhaustion(self):
        from scifort import Scifort
        api = self.sampler_owner()
        with Scifort.qmc_multinomial(api,[0.,.5,.5],4,self.stream(),scramble=False,bits=5) as sampler:
            points = sampler.random(4)
            # Four-point Sobol blocks place two points in each nonempty half.
            # SciPy 1.15.3 assigns the initial zero to the zero-probability category.
            np.testing.assert_array_equal(points,[[0,2,2]]*4)
            self.assertEqual(points.dtype,np.dtype('int32'))
            np.testing.assert_array_equal(points[:,0],0)
            np.testing.assert_array_equal(points.sum(axis=1),4)
            np.testing.assert_array_equal(sampler.reset().random(4),points)
            output = np.empty((4,3),dtype=np.int32,order='F')
            self.assertIs(sampler.reset().random(4,out=output),output)
            self.assertEqual(sampler.random(0).shape,(0,3))
        with Scifort.qmc_multinomial(api,[.2,.4,.4],8,self.stream(),scramble=False) as sampler:
            expected = qmc.MultinomialQMC([.2,.4,.4],8,
                engine=qmc.Sobol(1,scramble=False)).random(4)
            np.testing.assert_array_equal(sampler.random(4),expected)
        with Scifort.qmc_multinomial(api,[.25,.75],3,self.stream(),scramble=False,bits=3) as sampler:
            with self.assertRaises(ValueError): sampler.random(3)
            first = sampler.random(1)
            np.testing.assert_array_equal(first,[[1,2]])
        with Scifort.qmc_multinomial(api,[.25,.75],0,self.stream(),bits=1) as sampler:
            np.testing.assert_array_equal(sampler.random(10),np.zeros((10,2),dtype=np.int32))
        with self.assertRaises(ValueError):
            Scifort.qmc_multinomial(api,[.2,.2],1,self.stream())

    def test_normal_covariance_root_singular_and_reference(self):
        from scifort import Scifort
        api = self.sampler_owner()
        mean,root = np.array([1.,-2.]),np.array([[2.,.5],[0.,1.]])
        for options in [dict(cov=root.T@root),dict(cov_root=root),{}]:
            with Scifort.qmc_normal(api,mean,self.stream(),scramble=False,**options) as sampler:
                actual = sampler.random(8)
                expected = qmc.MultivariateNormalQMC(mean,engine=qmc.Sobol(2,scramble=False),
                                                     **options).random(8)
                np.testing.assert_allclose(actual,expected,atol=2e-14,rtol=2e-14)
                np.testing.assert_array_equal(sampler.reset().random(8),actual)
                self.assertEqual(sampler.random(0).shape,(0,2))
        with Scifort.qmc_normal(api,[1.,2.],self.stream(),cov=np.zeros((2,2))) as sampler:
            np.testing.assert_array_equal(sampler.random(4),[[1.,2.]]*4)
        with Scifort.qmc_normal(api,[0.,0.,0.],self.stream(),inv_transform=False) as sampler:
            self.assertTrue(np.isfinite(sampler.random(16)).all())
        with self.assertRaises(ValueError): Scifort.qmc_normal(api,[0.,0.],self.stream(),cov=-np.eye(2))
        with self.assertRaises(ValueError):
            Scifort.qmc_normal(api,[0.,0.],self.stream(),cov=np.eye(2),cov_root=np.eye(2))

    def test_disk_geometry_short_count_reset_and_fill(self):
        from scifort import Scifort
        api = self.sampler_owner()
        for mode in ['volume','surface']:
            state = self.stream()
            snapshot = state.state
            with Scifort.poisson_disk(api,2,state,radius=.25,hypersphere=mode,
                                      lower=[-2.,1.],upper=[-1.,2.]) as sampler:
                first = sampler.random(8)
                self.assertTrue(np.all(first >= [-2.,1.]) and np.all(first <= [-1.,2.]))
                rest = sampler.fill_space(batch_size=7)
                all_points = np.vstack([first,rest])
                distances = np.sqrt(((all_points[:,None]-all_points[None,:])**2).sum(axis=2))
                np.fill_diagonal(distances,np.inf)
                self.assertGreaterEqual(distances.min(),.25-1e-14)
                self.assertEqual(sampler.random(5).shape,(0,2))
                sampler.reset()
                state.set_state(snapshot)
                np.testing.assert_array_equal(sampler.random(8),first)
                with self.assertRaises(ValueError): sampler.fill_space(batch_size=0)
        with Scifort.poisson_disk(api,2,self.stream(),radius=2.) as sampler:
            output = np.empty((4,2),order='F')
            points = sampler.random(4,out=output)
            self.assertEqual(points.shape,(1,2))
            self.assertTrue(np.shares_memory(points,output))
            self.assertTrue(np.isnan(output[1:]).all())

    def test_sampler_type_lifetime_state_and_integer_mapping(self):
        from scifort import Scifort
        import copy
        import pickle
        api = self.sampler_owner()
        sampler = Scifort.qmc_normal(api,[0.,0.],self.stream())
        try:
            self.assertEqual(self.samplers.counts(sampler._handle,n=1,d=2).status,2)
            failed = self.samplers.points(self.stream(),sampler._handle,n=1,d=3)
            self.assertEqual(failed.status,1)
            self.assertTrue(np.isnan(failed.outputs['sample']).all())
            for action in [copy.copy,copy.deepcopy,pickle.dumps]:
                with self.assertRaises(TypeError): action(sampler)
            foreign = StateBuffer(C.CDLL(str(self.path)),self.stream().state)
            with self.assertRaises(TypeError): self.samplers.points(foreign,sampler._handle,n=0,d=2)
            invalid = StateBuffer(self.library,np.zeros(6,dtype=np.int64))
            self.assertEqual(self.samplers.points(invalid,sampler._handle,n=0,d=2).status,4)
        finally:
            sampler.close()
        sampler.close()
        with self.assertRaises(ValueError): sampler.random(1)
        sample = np.array([[0.,0.],[.5,.5],[1.,1.]])
        for endpoint in [False,True]:
            result = self.samplers.integers(sample,[-2147483648,-3],[2147483647,5],endpoint)
            self.assertEqual(result.status,0)
            width = np.array([4294967295,8],dtype=np.int64)+endpoint
            expected = np.array([-2147483648,-3])+np.minimum(np.floor(sample*width),width-1).astype(np.int64)
            np.testing.assert_array_equal(result.outputs['values'],expected)
        self.assertEqual(self.samplers.integers(sample,[2,0],[1,1],False).status,2)
        self.assertEqual(self.samplers.integers([[np.nan,0.]],[0,0],[1,1],False).status,3)
        self.assertEqual(self.samplers.integers([[1.1,0.]],[0,0],[1,1],False).status,3)
        self.assertEqual(self.samplers.integers([[.5]],[2],[2],True).outputs['values'][0,0],2)
        with self.assertRaises((ValueError,OverflowError)):
            self.samplers.integers([[.5]],[0],[2**31],False)

    def engine(self, method, **kwargs):
        from scifort import Scifort
        owner = types.SimpleNamespace(qmc_engine=self.engines)
        return Scifort.qmc_engine_owner(owner, method, 2, self.stream(), **kwargs)

    def test_persistent_sequences_reset_skip_and_scipy(self):
        for name in ['sobol', 'halton']:
            with self.engine(name, scramble=False) as engine:
                self.assertEqual(engine.num_generated,0)
                expected = getattr(qmc, name.capitalize())(2, scramble=False).random(8)
                actual = np.vstack([engine.random(3), engine.random(5)])
                self.assertEqual(engine.num_generated,8)
                np.testing.assert_array_equal(actual, expected)
                np.testing.assert_array_equal(engine.reset().random(8), expected)
                np.testing.assert_array_equal(engine.reset().fast_forward(4).random(4), expected[4:])
                self.assertEqual(engine.num_generated,8)
                self.assertEqual(engine.random(0).shape, (0,2))
            engine.close()
            self.assertTrue(engine.closed)
            with self.assertRaises(ValueError): engine.random(1)
            with self.assertRaises(ValueError): _ = engine.num_generated
        with self.engine('sobol', scramble=False) as engine:
            output = np.empty((4,2), order='F')
            self.assertIs(engine.random(4,out=output),output)
            with self.assertRaises(ValueError): engine.random(4,out=np.empty((4,2)))
            with self.assertRaises(ValueError): engine.random(-1)
        with self.engine('sobol', scramble=False, bits=3) as engine:
            first = engine.random_base2(2)
            self.assertEqual(first.shape, (4,2))
            engine.random_base2(2)
            with self.assertRaises(ValueError): engine.random(1)
            np.testing.assert_array_equal(engine.reset().random_base2(2), first)

    def test_scrambled_replay_lhs_strata_and_ownership(self):
        import copy
        import pickle
        for name in ['sobol', 'halton']:
            with self.engine(name) as first, self.engine(name) as second:
                points = first.random(8)
                np.testing.assert_array_equal(points, second.random(8))
                np.testing.assert_array_equal(points, first.reset().random(8))
                for action in [copy.copy, copy.deepcopy, pickle.dumps]:
                    with self.assertRaises(TypeError): action(first)
        with self.engine('latin_hypercube') as engine:
            sample = engine.random(11)
            self.assertEqual(engine.num_generated,11)
            self.assertEqual(engine.reset().num_generated,0)
            for column in sample.T:
                np.testing.assert_array_equal(np.sort((11*column).astype(int)), np.arange(11))
            with self.assertRaises(ValueError): engine.random(0)
            with self.assertRaises(ValueError): engine.fast_forward(1)
            with self.assertRaises(ValueError): engine.random_base2(2)
        with self.engine('latin_hypercube', strength=2) as engine:
            sample = engine.random(9)
            cells = np.floor(3*sample).astype(int)
            self.assertEqual(len(set(map(tuple,cells))),9)
            with self.assertRaises(ValueError): engine.random(8)

    def test_engine_raw_errors_and_counter_boundaries(self):
        bad = self.engines.create(self.stream(),0,2,False,30,1)
        self.assertEqual(bad.status,2)
        self.assertIsNone(bad.outputs['handle'])
        owner = self.engines.create(self.stream(),2,2,False,30,1).outputs['handle']
        try:
            bad_state = StateBuffer(self.library,np.zeros(6,dtype=np.int64))
            invalid = self.engines.random(bad_state,owner,-1,n=0,d=2)
            self.assertEqual(invalid.status,4)
            foreign = StateBuffer(C.CDLL(str(self.path)),self.stream().state)
            with self.assertRaises(TypeError): self.engines.random(foreign,owner,-1,n=1,d=2)
            self.assertEqual(self.engines.fast_forward(owner,2**31-1).status,0)
            self.assertEqual(self.engines.count(owner).outputs['count'],2**31-1)
            self.assertEqual(self.engines.fast_forward(owner,1).status,2)
            failed = self.engines.random(self.stream(),owner,-1,n=1,d=2)
            self.assertEqual(failed.status,2)
            self.assertTrue(np.isnan(failed.outputs['sample']).all())
            self.assertEqual(self.engines.random(self.stream(),owner,-1,n=0,d=3).status,1)
            self.engines.reset(owner)
            self.assertEqual(self.engines.random(self.stream(),owner,-1,n=1,d=2).status,0)
            other = self.engines.create(self.stream(),2,2,False,30,1).outputs['handle']
            other.close()
            self.assertFalse(owner.closed)
        finally:
            owner.close()

    def test_full_width_integer_mapping_and_exact_buffers(self):
        lower=np.array([-(2**63),2**40],dtype=np.int64)
        upper=np.array([-(2**63)+8,2**40+8],dtype=np.int64)
        sample=np.array([[0.,0.],[.5,.5],[1.,1.]])
        for endpoint in [False,True]:
            out=np.empty((3,2),dtype=np.int64,order='F')
            result=self.samplers.integers64(sample,lower,upper,endpoint,out={'values':out})
            self.assertEqual(result.status,0)
            self.assertIs(result.outputs['values'],out)
            expected=lower+np.array([[0,0],[4,4],[8 if endpoint else 7]*2],dtype=np.int64)
            np.testing.assert_array_equal(out,expected)
        singleton=self.samplers.integers64([[1.]],[2**63-1],[2**63-1],True)
        self.assertEqual(singleton.status,0)
        self.assertEqual(singleton.outputs['values'][0,0],2**63-1)
        for low,high,endpoint in [([-1],[2**63-1],False),([0],[2**63-1],True),([4],[3],False)]:
            result=self.samplers.integers64([[.5]],low,high,endpoint)
            self.assertEqual(result.status,2)
            np.testing.assert_array_equal(result.outputs['values'],[[0]])
        for value in [np.nan,np.inf,-np.inf,-.1,1.1]:
            self.assertEqual(self.samplers.integers64([[value]],[0],[8],False).status,3)
        with self.assertRaises((ValueError,TypeError)):
            self.samplers.integers64([[.5]],[0],np.array([2**63],dtype=np.uint64),False)
        with self.assertRaises(TypeError):
            self.samplers.integers64([[.5]],[0],[8],False,out={'values':np.empty((1,1),dtype=np.int32)})

    def test_discrepancies_and_update_independent_scipy_values(self):
        for index,method in enumerate(['CD','WD','MD','L2-star'],1):
            result = self.api.discrepancy(SAMPLE,method=index)
            self.assertEqual(result.status,0)
            self.assertAlmostEqual(result.outputs['value'],qmc.discrepancy(SAMPLE,method=method),places=13)
        point = np.array([.23,.67])
        initial = self.api.discrepancy(SAMPLE,iterative=True).outputs['value']
        result = self.api.update_discrepancy(point,SAMPLE,initial)
        self.assertEqual(result.status,0)
        expected = qmc.discrepancy(np.vstack([SAMPLE,point]))
        self.assertAlmostEqual(result.outputs['value'],expected,places=13)

    def test_scale_layout_strides_and_reverse(self):
        lower,upper = np.array([-2.,1.]),np.array([3.,5.])
        for sample in [SAMPLE,np.asfortranarray(SAMPLE),np.tile(SAMPLE,(2,1))[::2]]:
            original = sample.copy()
            result = self.api.scale(sample,lower,upper)
            self.assertEqual(result.status,0)
            np.testing.assert_allclose(result.outputs['scaled'],qmc.scale(sample,lower,upper),rtol=1e-15)
            reverse = self.api.scale(result.outputs['scaled'],lower,upper,reverse=True)
            np.testing.assert_allclose(reverse.outputs['scaled'],sample,atol=1e-15)
            np.testing.assert_array_equal(sample,original)
        self.assertEqual(self.api.scale(np.empty((0,2)),lower,upper).status,0)
        self.assertEqual(self.api.scale(np.empty((3,0)),np.empty(0),np.empty(0)).status,0)

    def test_geometric_discrepancy_independent_scipy_values(self):
        for method_id,method in enumerate(['mindist','mst'],1):
            for metric_id,metric in enumerate(['euclidean','cityblock'],1):
                result = self.api.geometric_discrepancy(SAMPLE,method_id,metric_id)
                self.assertEqual(result.status,0)
                expected = qmc.geometric_discrepancy(SAMPLE,method=method,metric=metric)
                self.assertAlmostEqual(result.outputs['value'],expected,places=13)

    def test_radical_inverse_exact_values_scramble_replay_and_empty_state(self):
        state = self.stream()
        before = state.state
        for base in [2,3,7]:
            result = self.api.van_der_corput(state,base=base,start_index=5,n=13)
            self.assertEqual(result.status,0)
            expected = [radical_inverse(k,base) for k in range(5,18)]
            np.testing.assert_allclose(result.outputs['sequence'],expected,atol=2e-16,rtol=0)
            np.testing.assert_array_equal(state.state,before)
        snapshot = state.state
        one = self.api.van_der_corput(state,base=3,n=11,scramble=True)
        consumed = state.state
        state.set_state(snapshot)
        two = self.api.van_der_corput(state,base=3,n=11,scramble=True)
        np.testing.assert_array_equal(one.outputs['sequence'],two.outputs['sequence'])
        np.testing.assert_array_equal(state.state,consumed)
        self.assertFalse(np.array_equal(consumed,snapshot))
        self.assertTrue(np.all((one.outputs['sequence'] >= 0)&(one.outputs['sequence'] < 1)))
        before = state.state
        self.assertEqual(self.api.van_der_corput(state,n=0,scramble=True).status,0)
        np.testing.assert_array_equal(state.state,before)
        boundary = self.api.van_der_corput(state,start_index=np.iinfo(np.intc).max,n=1)
        self.assertEqual(boundary.status,0)
        self.assertEqual(boundary.outputs['sequence'][0],radical_inverse(np.iinfo(np.intc).max,2))
        output = np.full(2,42.)
        result = self.api.van_der_corput(state,start_index=np.iinfo(np.intc).max,n=2,
                                       scramble=True,out={'sequence':output})
        self.assertEqual(result.status,2)
        np.testing.assert_array_equal(output,[42.,42.])
        np.testing.assert_array_equal(state.state,before)

    def test_optimizers_copy_inputs_replay_and_preserve_column_strata(self):
        sample = np.random.default_rng(123).random((10,2))
        original = sample.copy()
        state = self.stream()
        before = state.state
        result = self.api.random_cd(state,sample,n_iters=40,n_nochange=15)
        self.assertEqual(result.status,0)
        optimized = result.outputs['optimized']
        for j in range(2):
            np.testing.assert_array_equal(np.sort(optimized[:,j]),np.sort(sample[:,j]))
        self.assertLessEqual(qmc.discrepancy(optimized),qmc.discrepancy(sample)+1e-14)
        self.assertLessEqual(result.outputs['n_accepted'],result.outputs['n_performed'])
        self.assertLessEqual(result.outputs['n_performed'],40)
        state.set_state(before)
        replay = self.api.random_cd(state,sample,n_iters=40,n_nochange=15)
        np.testing.assert_array_equal(replay.outputs['optimized'],optimized)
        lloyd = self.api.lloyd(sample,maxiter=1)
        self.assertEqual(lloyd.status,0)
        self.assertTrue(np.all((lloyd.outputs['optimized'] >= 0)&(lloyd.outputs['optimized'] <= 1)))
        self.assertEqual(lloyd.outputs['n_iterations'],1)
        np.testing.assert_array_equal(sample,original)
        skipped = self.api.lloyd(sample,maxiter=0)
        np.testing.assert_array_equal(skipped.outputs['optimized'],sample)
        self.assertEqual(skipped.outputs['n_iterations'],0)
        before = state.state
        self.assertEqual(self.api.random_cd(state,np.empty((0,2))).status,0)
        np.testing.assert_array_equal(state.state,before)

    def test_invalid_data_options_shapes_aliases_and_state_ownership(self):
        for sample in [np.empty((0,2)),np.array([[np.nan,.3]]),np.array([[np.inf,.3]]),
                       np.array([[-.1,.3]]),np.array([[1.1,.3]])]:
            result = self.api.discrepancy(sample)
            self.assertEqual(result.status,2)
            self.assertTrue(np.isnan(result.outputs['value']))
        for method in [0,5]:
            self.assertEqual(self.api.discrepancy(SAMPLE,method=method).status,2)
        self.assertEqual(self.api.geometric_discrepancy(SAMPLE,metric=3).status,2)
        with self.assertRaises(ValueError):
            self.api.scale(SAMPLE,np.zeros(3),np.ones(2))
        with self.assertRaises(ValueError):
            self.api.scale(SAMPLE,np.zeros(2),np.ones(2),out={'scaled':SAMPLE})
        with self.assertRaises(TypeError):
            self.api.discrepancy(SAMPLE,iterative=1)
        foreign = StateBuffer(C.CDLL(str(self.path)),self.stream().state)
        with self.assertRaises(TypeError):
            self.api.van_der_corput(foreign,n=3)
        bad = StateBuffer(self.library,np.zeros(6,dtype=np.int64))
        result = self.api.van_der_corput(bad,n=0)
        self.assertEqual(result.status,4)
        state = self.stream()
        before = state.state
        self.assertEqual(self.api.random_cd(state,SAMPLE,n_iters=-1).status,2)
        np.testing.assert_array_equal(state.state,before)
        self.assertEqual(self.api.lloyd(SAMPLE,tol=-1).status,2)

    def test_full_api_owner_construction(self):
        if os.environ.get('SCIFORT_QMC_BASELINE'):
            self.skipTest('full owner construction requires the complete library')
        from scifort import Scifort
        owner = Scifort(self.path,dll_directories=self.directories)
        self.assertEqual(owner.qmc.discrepancy(SAMPLE).status,0)
        state = owner.rng(12345)
        result = owner.qmc.van_der_corput(state,n=8)
        self.assertEqual(result.status,0)
        np.testing.assert_array_equal(result.outputs['sequence'],[0.,.5,.25,.75,.125,.625,.375,.875])

    def test_native_fortran_and_c_cpp_clients(self):
        include_flags = [x for folder in self.includes for x in ('-I',str(folder))]
        suffix = '.exe' if os.name == 'nt' else ''
        native = self.folder/('native-client'+suffix)
        run([self.compiler,*self.flags,*include_flags,'-J',self.folder,
             ROOT/'test/qmc_reference.f90',ROOT/'test/test_qmc_c_api.f90',
             *self.links,'-o',native],cwd=self.folder)
        self.assertIn('PASS',run([native],env=self.environment))
        sampler = self.folder/('sampler-native-client'+suffix)
        run([self.compiler,*self.flags,*include_flags,'-J',self.folder,
             ROOT/'test/test_qmc_sampler_c_api.f90',*self.links,'-o',sampler],cwd=self.folder)
        self.assertIn('PASS',run([sampler],env=self.environment))
        for compiler,standard in [('gcc','c11'),('g++','c++11')]:
            driver = Path(self.compiler).with_name(compiler+('.exe' if os.name=='nt' else ''))
            if not driver.exists():
                driver = shutil.which(compiler)
            if not driver:
                self.fail(f'{compiler} required for header/client checks')
            client = self.folder/(compiler.replace('+','p')+'-client'+suffix)
            run([driver,'-std='+standard,'-Wall','-Wextra','-Werror','-I',ROOT/'include',
                 ROOT/'bindings/python/tests/fixtures/qmc_c_client.c',self.path,'-lm','-o',client],cwd=self.folder)
            self.assertIn('PASS',run([client],env=self.environment))


if __name__ == '__main__':
    unittest.main()
