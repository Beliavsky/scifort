# SPDX-License-Identifier: MIT
"""Typed/indexed foreign objectives agree with original shaped native callbacks."""
import ctypes as C
import importlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
import unittest
import numpy as np
from scifort import ElementwiseSolvers
import test_quadrature_c_api as fixture


BASE_METHODS=('find_root','find_minimum','bracket_root','bracket_minimum')
METHODS=tuple(method+'_'+mode for mode in ('typed','indexed') for method in BASE_METHODS)
FIELDS=(('x','f_x','xl','xr','fl','fr','nit','nfev','status','success'),
        ('x','f_x','xl','xm','xr','fl','fm','fr','nit','nfev','status','success'),
        ('xl','xr','fl','fr','nfev','nit','status','success'),
        ('xl','xm','xr','fl','fm','fr','nit','nfev','status','success'))


class Metadata:
    bias=0.25


class ElementwiseTokensTests(unittest.TestCase):
    roots=tuple('src/c_api/generated/'+stem+'_generated.f90' for stem in
        ('elementwise_token_ownership','elementwise_tokens','elementwise_typed_roots',
         'elementwise_typed_minimize','elementwise_indexed_roots','elementwise_indexed_minimize'))
    build_label=os.environ.get('SCIFORT_ELEMENTWISE_TOKEN_BUILD_LABEL','elementwise-tokens')

    @classmethod
    def setUpClass(cls):
        package=os.environ.get('SCIFORT_ELEMENTWISE_TOKEN_PACKAGE','scifort')
        generated=importlib.import_module(package+'._generated')
        original,plan=fixture._generated,fixture.PLAN
        fixture._generated=SimpleNamespace(Quadrature=generated.Elementwise_typed_roots)
        selected=os.environ.get('SCIFORT_ELEMENTWISE_TOKEN_PLAN')
        if selected:fixture.PLAN=json.loads((fixture.ROOT/selected).read_text())
        try:fixture.QuadratureTests.setUpClass.__func__(cls)
        finally:fixture._generated,fixture.PLAN=original,plan
        empty=SimpleNamespace(_specs={})
        groups=dict(elementwise_roots=empty,elementwise_minimize=empty,
                    elementwise_typed_roots=cls.raw)
        for stem in ('elementwise_tokens','elementwise_typed_minimize',
                     'elementwise_indexed_roots','elementwise_indexed_minimize'):
            groups[stem]=getattr(generated,stem.capitalize())(cls.library)
        cls.solvers=ElementwiseSolvers(SimpleNamespace(**groups))
        reference=cls.folder/('token-reference-'+cls.__name__+('.dll' if os.name=='nt' else '.so'))
        fixture.run([cls.compiler,*cls.flags,'-shared','-fPIC','-I',cls.folder,'-J',cls.folder,
            fixture.ROOT/'test/elementwise_token_reference.f90',*cls.objects,'-o',reference],
            cwd=cls.folder)
        cls.reference_library=C.CDLL(str(reference))
        cls.reference=cls.reference_library.token_reference
        cls.reference.argtypes=[C.c_int,
            np.ctypeslib.ndpointer(dtype=np.float64,ndim=2,flags='F_CONTIGUOUS'),
            np.ctypeslib.ndpointer(dtype=np.intc,ndim=1,flags='C_CONTIGUOUS'),C.POINTER(C.c_int)]
        cls.reference.restype=None

    def test_eight_methods_match_every_native_field_and_callback_count(self):
        base=2**60
        source=np.array([[base+1],[base+2]],dtype=np.int64)
        metadata=Metadata()
        args=[self.solvers.typed_argument(value) for value in
              (source,np.array(['low ','high','low ']),np.array([False,True,False]),metadata)]
        source[:]=base+100
        try:
            for which,name in enumerate(METHODS):
                with self.subTest(method=name):
                    native=np.empty((6,12),order='F')
                    counts=np.zeros(128,dtype=np.intc)
                    used=C.c_int()
                    self.reference(which,native,counts,C.byref(used))
                    trace=[]
                    def objective(x,parameters,indices=None):
                        self.assertFalse(x.flags.writeable)
                        if indices is not None:
                            self.assertEqual(tuple(p.size for p in parameters),(2,3,3,1))
                            self.assertFalse(indices.flags.writeable)
                            parameters=tuple(np.take(p,indices[i]) for i,p in enumerate(parameters))
                        else:
                            for p in parameters:self.assertFalse(p.flags.writeable)
                        self.assertEqual(parameters[0].dtype,np.dtype(np.int64))
                        self.assertEqual(parameters[2].dtype,np.dtype(bool))
                        self.assertTrue(all(p is metadata for p in parameters[3]))
                        target=(parameters[0]-np.int64(base)).astype(float)
                        target+=np.where(parameters[1]=='high',0.25,0.125)
                        target+=metadata.bias
                        target+=parameters[2]*0.5
                        trace.append(x.size)
                        delta=x-target
                        return delta if which%2==0 else delta**2
                    method=which%4
                    if method<2:
                        points=np.array([-5.,5.] if method==0 else [-10.,0.,10.])
                        initial=np.broadcast_to(points[:,None,None],(points.size,2,3))
                        options={}
                    else:
                        initial=np.full((2,3),-5. if method==2 else 0.)
                        options=dict(xr0=5.) if method==2 else dict(xl0=-10.,xr0=10.)
                    result=getattr(self.solvers,name)(objective,initial,args,**options)
                    self.assertEqual(result.shape,(2,3))
                    self.assertEqual(trace,list(counts[:used.value]))
                    for column,field in enumerate(FIELDS[method]):
                        np.testing.assert_equal(getattr(result,field).ravel(order='F'),native[:,column])
        finally:
            for argument in args:argument.close()

    def test_exact_large_integers_strings_shapes_and_empty_grids(self):
        large=10**80
        with self.solvers.typed_argument([[large+1],[large+2]]) as integer:
            with self.solvers.typed_argument(np.array(['\u03b1','\u03b2','\u03b1'])) as text:
                self.assertEqual(integer.shape,(2,1))
                self.assertFalse(integer.values.flags.writeable)
                def objective(x,p):
                    target=np.array([value-large for value in p[0]],dtype=float)
                    target+=np.where(p[1]=='\u03b1',0.125,0.25)
                    return x-target
                bracket=np.broadcast_to(np.array([0.,4.])[:,None,None],(2,2,3))
                result=self.solvers.find_root_typed(objective,bracket,[integer,text])
                np.testing.assert_equal(result.x,[[1.125,1.25,1.125],[2.125,2.25,2.125]])
        for shape in [(),(2,), (2,1), (1,)*14+(2,)]:
            with self.solvers.typed_argument(np.full(shape,2)) as argument:
                bracket=np.broadcast_to(np.array([0.,4.]).reshape((2,)+(1,)*len(shape)),(2,)+shape)
                result=self.solvers.find_root_typed(lambda x,p:x-p[0],bracket,[argument])
                self.assertEqual(result.shape,shape)
                np.testing.assert_allclose(result.x,2.)
        with self.solvers.typed_argument(np.empty((2,0),dtype=object)) as argument:
            def unexpected(*args):raise AssertionError('empty objective evaluated')
            result=self.solvers.find_root_indexed(unexpected,np.empty((2,2,0)),[argument])
            self.assertEqual(result.shape,(2,0))

    def test_closure_exceptions_stopping_and_concurrency(self):
        def work(target):
            argument=self.solvers.typed_argument(target)
            try:
                def objective(x,p):
                    argument.close()
                    return x-np.asarray(p[0],dtype=float)-np.asarray(p[1],dtype=float)
                result=self.solvers.find_root_typed(objective,[0.,20.],[argument,argument])
                self.assertTrue(argument.closed)
                self.assertTrue(result.success.item())
                return result.x.item()
            finally:argument.close()
        with ThreadPoolExecutor(max_workers=4) as pool:
            np.testing.assert_allclose(list(pool.map(work,range(1,9))),np.arange(1,9)*2)
        with self.solvers.typed_argument(2) as argument:
            error=KeyboardInterrupt('exact typed objective exception')
            def fail(*args):raise error
            for method in (self.solvers.find_root_typed,self.solvers.find_root_indexed):
                with self.assertRaises(KeyboardInterrupt) as caught:method(fail,[0.,4.],[argument])
                self.assertIs(caught.exception,error)
            stopped=self.solvers.find_root_typed(lambda x,p:x-np.asarray(p[0],dtype=float),[0.,4.],[argument],
                callback=lambda state:True)
            self.assertEqual(stopped.status.item(),-4)
            def outer(x,p):
                inner=self.solvers.find_root_indexed(lambda a,b,i:a-np.asarray(b[0][i[0]],dtype=float),
                    [0.,4.],[argument])
                self.assertAlmostEqual(inner.x.item(),2.)
                return x-np.asarray(p[0],dtype=float)
            self.assertTrue(self.solvers.find_root_typed(outer,[0.,4.],[argument]).success.item())


if __name__=='__main__':unittest.main(verbosity=2)
