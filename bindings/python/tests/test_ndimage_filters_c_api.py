# SPDX-License-Identifier: MIT
"""Generated image filtering: every native overload and both multi-result layouts."""
import json
import re
import shutil
import unittest
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy import ndimage
from build_library import ROOT
from scifort import _generated
from scifort.ndimage import NDImage
import test_quadrature_c_api as fixture

GROUPS=('ndimage_filters','ndimage_fourier','ndimage_gaussian','ndimage_generic',
        'ndimage_grey','ndimage_order','ndimage_vectorized')


def dims(shape):return np.array(shape,dtype=np.intc)
def flat(value):return np.array(value.ravel(order='F'),copy=True)


def batch_value(windows,xcomplex,ycomplex):
    if xcomplex and not ycomplex:return np.mean(abs(windows),axis=0)
    result=np.mean(windows,axis=0)
    if ycomplex and not xcomplex:result=result+1j*np.mean(windows**2,axis=0)
    return result


class NDImageFilterTests(unittest.TestCase):
    roots=('src/c_api/generated/quadrature_generated.f90',)+tuple(
        'src/c_api/generated/'+g+'_generated.f90' for g in GROUPS)
    build_label='ndimage-filters-c-api'
    setup_fixture=staticmethod(fixture.QuadratureTests.setUpClass.__func__)

    @classmethod
    def setUpClass(cls):
        cls.setup_fixture(cls)
        cls.groups={g:getattr(_generated,g[0].upper()+g[1:])(cls.library) for g in GROUPS}
        cls.recipes={g:json.loads((ROOT/'bindings/cabi_config/forwarding'/(g+'.json')).read_text())['entries'] for g in GROUPS}
        cls.api=NDImage(cls.groups)
        cls.called=set()

    def example(self,group,entry):
        name=entry.get('specific',entry['target'])
        runtime=entry['rank_dispatch']['arrays']
        metadata=self.groups[group]._specs[entry['name']]['metadata']
        args=[dict(name=n,type=a['category'],rank=a['rank'],assumed_rank=n in runtime)
              for n,a in metadata.items()]
        argmap={a['name']:a for a in args}
        xc=argmap['x']['type'].startswith('complex');yc=argmap['y']['type'].startswith('complex')
        x=(np.arange(20.).reshape(4,5)+1)/7
        if group=='ndimage_fourier':x=np.fft.fftn(x)
        elif xc:x=x+.2j*np.cos(x)
        multi=name.startswith('vectorized_filter_multi_')
        ys=(*x.shape,2) if multi else x.shape
        if multi and entry['name'].endswith('_flat'):ys=(x.size,2)
        options=dict(x=flat(x),x_shape=dims(x.shape),y_shape=dims(ys),n_y=int(np.prod(ys)))
        kernel=np.array([[1.,0.,-1.],[2.,0.,-2.],[1.,0.,-1.]])/7
        line=np.array([1.,2.,4.])/7
        if xc:kernel=kernel+.3j*kernel;line=line+.3j*line
        for a in args:
            n=a['name']
            if a.get('assumed_rank') and n not in ('x','y'):
                if n=='weights':options[n]=flat(kernel);options[n+'_shape']=dims(kernel.shape)
                else:options[n]=None;options[n+'_shape']=np.empty(0,np.intc)
            elif n=='weights':options[n]=line
            elif n=='sizes':options[n]=np.array([3,3],np.intc) if a['rank'] else 3
            elif n=='sigma':options[n]=np.array([.7,1.1]) if a['rank'] else .8
            elif n=='shift':options[n]=np.array([.25,-.4]) if a['rank'] else .25
            elif n=='filter_size':options[n]=3
            elif n=='axis':options[n]=1
            elif n=='rank_value':options[n]=2
            elif n=='percentile':options[n]=35.
        callback=next(iter(entry.get('callback_adapters',{})),None)
        if callback in ('derivative','derivative2'):
            def operator(xs,values,axis,ys,mode,fill):
                for a in (xs,values,axis,ys,mode,fill):self.assertFalse(a.flags.writeable)
                np.testing.assert_array_equal(xs,x.shape);np.testing.assert_array_equal(ys,x.shape)
                self.assertIn(int(axis[0]),(1,2));self.assertEqual(int(mode[0]),0)
                return (int(axis[0])+1)*values+fill[0]
            options[callback]=operator
        elif name.startswith('generic_filter1d'):
            def operator(values):
                self.assertFalse(values.flags.writeable)
                return np.array([np.mean(values[i:i+3]) for i in range(x.shape[0])])
            options[callback]=operator
        elif name.startswith('generic_filter_'):
            def operator(values):
                self.assertFalse(values.flags.writeable)
                return np.array([np.mean(values)])
            options[callback]=operator
        elif callback:
            def operator(windows):
                self.assertFalse(windows.flags.writeable)
                value=batch_value(windows,xc,yc)
                return np.vstack([value,np.max(abs(windows),axis=0)]) if multi else value
            options[callback]=operator
        reference=None
        parameter=lambda n:options[n]
        if group=='ndimage_fourier':
            method=next(n for n in ('gaussian','uniform','shift','ellipsoid') if 'fourier_'+n in name)
            key='sigma' if method=='gaussian' else 'shift' if method=='shift' else 'sizes'
            reference=getattr(ndimage,'fourier_'+method)(x,parameter(key),axis=0)
        elif name.startswith('gaussian1d'):reference=ndimage.gaussian_filter1d(x,.8,axis=0)
        elif name.startswith(('gaussian_real','gaussian_complex')):reference=ndimage.gaussian_filter(x,parameter('sigma'))
        elif name.startswith('gradient_magnitude'):reference=ndimage.gaussian_gradient_magnitude(x,parameter('sigma'))
        elif name.startswith('gaussian_laplace'):reference=ndimage.gaussian_laplace(x,parameter('sigma'))
        elif name.startswith('generic_gradient'):reference=np.sqrt(13*x*x)
        elif name.startswith('generic_laplace'):reference=5*x
        elif name.startswith('generic_filter1d'):reference=ndimage.uniform_filter1d(x,3,axis=0)
        elif name.startswith('generic_filter_'):reference=ndimage.uniform_filter(x,3)
        elif name.startswith('vectorized_filter'):
            value=ndimage.uniform_filter(abs(x) if xc and not yc else x,3)
            if yc and not xc:value=value+1j*ndimage.uniform_filter(x*x,3)
            reference=np.stack([value,ndimage.maximum_filter(abs(x),3)],axis=-1) if multi else value
            reference=reference.reshape(ys,order='F')
        elif name.startswith('uniform1d'):reference=ndimage.uniform_filter1d(x,3,axis=0)
        elif name.startswith('uniform_'):reference=ndimage.uniform_filter(x,parameter('sizes'))
        elif name.startswith(('correlate1d','convolve1d')):
            reference=getattr(ndimage,'correlate1d' if name.startswith('correlate') else 'convolve1d')(x,line,axis=0)
        elif name.startswith(('correlate_','convolve_')):
            reference=getattr(ndimage,'correlate' if name.startswith('correlate') else 'convolve')(x,kernel)
        elif name in ('sobel_nd','prewitt_nd'):reference=getattr(ndimage,name.removesuffix('_nd'))(x,axis=0)
        elif name=='laplace_nd':reference=ndimage.laplace(x)
        elif name in ('minimum_filter1d_nd','maximum_filter1d_nd'):
            reference=getattr(ndimage,name.removesuffix('_nd'))(x,3,axis=0)
        elif name.startswith(('minimum_','maximum_','median_filter')):
            method='median_filter' if name.startswith('median') else 'minimum_filter' if name.startswith('minimum') else 'maximum_filter'
            reference=getattr(ndimage,method)(x,3)
        elif name.startswith('rank_filter'):reference=ndimage.rank_filter(x,2,size=3)
        elif name.startswith('percentile_filter'):reference=ndimage.percentile_filter(x,35,size=3)
        elif group=='ndimage_grey':reference=getattr(ndimage,name.removesuffix('_nd'))(x,size=3)
        self.assertIsNotNone(reference,name)
        return options,reference,ys,yc

    def test_every_native_overload_against_references(self):
        for group in GROUPS:
            for entry in self.recipes[group]:
                with self.subTest(group=group,method=entry['name']):
                    options,expected,shape,complex_output=self.example(group,entry)
                    result=getattr(self.groups[group],entry['name'])(**options)
                    self.assertEqual(result.status,0,(group,entry['name']))
                    value=result.outputs['y'].reshape(shape,order='F')
                    self.assertEqual(value.dtype.kind,'c' if complex_output else 'f')
                    np.testing.assert_allclose(value,expected,rtol=3e-11,atol=3e-12)
                    self.called.add((group,entry['name']))
        self.assertEqual(len(self.called),75)
        self.assertEqual(len({e.get('specific',e['target']) for rows in self.recipes.values() for e in rows}),71)

    def test_numpy_gaussian_uniform_and_selected_axes(self):
        base=np.sin(np.arange(60.).reshape(3,4,5)/7)+.1*np.arange(60.).reshape(3,4,5)
        for x in (base,base+.3j*np.cos(base),base[::-1,:,::2],base.astype('>f8')):
            for name,parameter in (('gaussian_filter',(.7,1.1)),('uniform_filter',(2,3))):
                kw=dict(axes=(-1,0),mode=('mirror','wrap'),cval=.3)
                if name=='gaussian_filter':kw.update(order=(1,0),radius=(2,3))
                actual=getattr(self.api,name)(x,parameter,**kw)
                expected=getattr(ndimage,name)(x,parameter,**kw)
                np.testing.assert_allclose(actual,expected,rtol=3e-11,atol=3e-12)
            np.testing.assert_allclose(self.api.gaussian_filter(x,.8,axes=()),x)
            for name,parameter in (('gaussian_filter1d',.8),('uniform_filter1d',4)):
                kw=dict(axis=-1,mode='constant',cval=.2)
                if name=='uniform_filter1d':kw['origin']=1
                np.testing.assert_allclose(getattr(self.api,name)(x,parameter,**kw),
                    getattr(ndimage,name)(x,parameter,**kw),rtol=3e-11,atol=3e-12)

    def test_all_grayscale_optional_presence_combinations(self):
        x=np.arange(20.,dtype=float).reshape(4,5)/7
        foot=np.ones((3,3),np.intc)
        structure=np.arange(9.,dtype=float).reshape(3,3)/10
        optional=('sizes','footprint','structure','origin','axes','modes')
        values=dict(sizes=np.array([3,3],np.intc),footprint=flat(foot),
            structure=flat(structure),origin=np.zeros(2,np.intc),
            axes=np.array([1,2],np.intc),modes=np.zeros(2,np.intc))
        for entry in self.recipes['ndimage_grey']:
            for bits in range(64):
                with self.subTest(method=entry['name'],presence=bits):
                    options=dict(x=flat(x),x_shape=dims(x.shape),y_shape=dims(x.shape),n_y=x.size)
                    for j,name in enumerate(optional):
                        present=bool(bits & (1<<j))
                        options[name]=values[name] if present else None
                        if name in ('footprint','structure'):
                            options[name+'_shape']=dims((3,3)) if present else dims(())
                    result=getattr(self.groups['ndimage_grey'],entry['name'])(**options)
                    self.assertEqual(result.status,0)
                    expected=getattr(ndimage,entry['name'])(x,size=None if bits & 6 else (3,3),
                        footprint=foot.astype(bool) if bits & 2 else None,
                        structure=structure if bits & 4 else None)
                    np.testing.assert_allclose(result.outputs['y'].reshape(x.shape,order='F'),
                        expected,rtol=3e-11,atol=3e-12)

    def test_concurrent_native_filters_and_callbacks(self):
        def calculate(index):
            x=np.sin(np.arange(30.).reshape(5,6)+index)
            a=self.api.gaussian_filter(x,.7)
            b=self.api.generic_filter(x,lambda values:np.mean(values)+index,size=3)
            return (a,ndimage.gaussian_filter(x,.7),b,ndimage.uniform_filter(x,3)+index)
        with ThreadPoolExecutor(max_workers=4) as pool:
            for a,expected_a,b,expected_b in pool.map(calculate,range(12)):
                np.testing.assert_allclose(a,expected_a,rtol=3e-11,atol=3e-12)
                np.testing.assert_allclose(b,expected_b,rtol=3e-11,atol=3e-12)

    def test_numpy_kernels_orders_and_grey_stencils(self):
        x=(np.arange(60.).reshape(3,4,5)**1.2)/9
        for name in ('convolve','correlate'):
            w=np.arange(8.).reshape(2,2,2)/11
            for a,b in ((x,w),(x+.2j*x,w+.1j*w)):
                np.testing.assert_allclose(getattr(self.api,name)(a,b,mode='mirror'),
                    getattr(ndimage,name)(a,b,mode='mirror'),rtol=3e-11,atol=3e-12)
        for name in ('convolve1d','correlate1d'):
            for origin in (-1,0):
                np.testing.assert_allclose(getattr(self.api,name)(x,[1.,2.,-1.,.5],axis=-1,origin=origin),
                    getattr(ndimage,name)(x,[1.,2.,-1.,.5],axis=-1,origin=origin),rtol=3e-11,atol=3e-12)
        foot=np.array([[1,0,1],[1,1,0]],bool)
        for name in ('minimum_filter','maximum_filter','median_filter','rank_filter','percentile_filter'):
            args=(-2,) if name=='rank_filter' else (35.,) if name=='percentile_filter' else ()
            kw=dict(footprint=foot,axes=(2,0),origin=(0,-1),mode='wrap')
            np.testing.assert_allclose(getattr(self.api,name)(x,*args,**kw),
                getattr(ndimage,name)(x,*args,**kw),rtol=3e-11,atol=3e-12)
        structure=np.array([[.2,.1,-.3],[.4,0.,.6]])
        for name in ('grey_dilation','grey_erosion','grey_opening','grey_closing',
                     'morphological_gradient','morphological_laplace','white_tophat','black_tophat'):
            kw=dict(footprint=foot,structure=structure,axes=(2,0),origin=(0,0),mode='wrap')
            np.testing.assert_allclose(getattr(self.api,name)(x,**kw),
                getattr(ndimage,name)(x,**kw),rtol=3e-11,atol=3e-12)
        for name,origin in (('grey_erosion',(0,-1)),('grey_erosion',(1,0)),
                            ('grey_dilation',(-2,0))):
            kw=dict(footprint=foot,structure=structure,axes=(2,0),origin=origin,mode='nearest')
            np.testing.assert_allclose(getattr(self.api,name)(x,**kw),
                getattr(ndimage,name)(x,**kw),rtol=3e-11,atol=3e-12)
        for name,origin in (('grey_dilation',(0,-1)),('grey_erosion',(-2,0))):
            with self.assertRaises(ValueError):
                getattr(ndimage,name)(x,footprint=foot,structure=structure,axes=(2,0),origin=origin)
            with self.assertRaises(ValueError):
                getattr(self.api,name)(x,footprint=foot,structure=structure,axes=(2,0),origin=origin)

    def test_numpy_generic_callbacks_and_reentry(self):
        x=np.arange(20.).reshape(4,5)/7
        for a in (x,x+.3j*np.cos(x)):
            kw=dict(size=(3,2),mode='wrap',origin=(0,-1),extra_arguments=(2.,),extra_keywords={'bias':.3})
            actual=self.api.generic_filter(a,lambda v,scale,bias:scale*np.mean(v)+bias,**kw)
            expected=2*ndimage.uniform_filter(a,(3,2),mode='wrap',origin=(0,-1))+.3
            np.testing.assert_allclose(actual,expected,rtol=3e-11,atol=3e-12)
            def line(values,result):
                self.assertFalse(values.flags.writeable)
                result[:]=[np.mean(values[i:i+4]) for i in range(result.size)]
            np.testing.assert_allclose(self.api.generic_filter1d(a,line,4,axis=1,origin=1),
                ndimage.uniform_filter1d(a,4,axis=1,origin=1),rtol=3e-11,atol=3e-12)
        def derivative(a,axis,out,mode,cval,scale):
            self.assertFalse(a.flags.writeable)
            out[:]=scale*self.api.correlate1d(a,[1.,-2.,1.],axis=axis,mode=mode,cval=cval)
        np.testing.assert_allclose(self.api.generic_laplace(x,derivative,extra_arguments=(1.,)),
            ndimage.laplace(x),rtol=3e-11,atol=3e-12)
        actual=self.api.generic_gradient_magnitude(x,ndimage.sobel,axes=(1,),mode=('wrap',))
        np.testing.assert_allclose(actual,abs(ndimage.sobel(x,axis=1,mode='wrap')),rtol=3e-11,atol=3e-12)
        complex_x=x+.2j*np.cos(x)
        fill=.3-.4j
        seen=[]
        def metadata(a,axis,out,mode,cval):
            self.assertFalse(a.flags.writeable)
            self.assertEqual(cval,fill)
            seen.append((axis,mode))
            return (axis+1)*a+cval
        actual=self.api.generic_laplace(complex_x,metadata,axes=(1,0),
            mode=('wrap','constant'),cval=fill)
        np.testing.assert_allclose(actual,3*complex_x+2*fill,rtol=3e-11,atol=3e-12)
        self.assertEqual(seen,[(1,'wrap'),(0,'constant')])
        marker=RuntimeError('original image callback exception')
        def failed(*args,**kwargs):raise marker
        with self.assertRaises(RuntimeError) as caught:self.api.generic_filter(x,failed,size=3)
        self.assertIs(caught.exception,marker)

    def test_numpy_vectorized_mixed_valid_multi_and_rank15(self):
        x=np.arange(20.).reshape(4,5)/7
        for a in (x,x+.2j*np.cos(x)):
            actual=self.api.vectorized_filter(a,np.mean,size=(3,2),mode='valid',batch_size=2)
            windows=np.lib.stride_tricks.sliding_window_view(a,(3,2))
            np.testing.assert_allclose(actual,np.mean(windows,axis=(-2,-1)),rtol=3e-11,atol=3e-12)
            def multi(windows,axis):return np.vstack([np.mean(windows,axis=axis),np.max(abs(windows),axis=axis)])
            expected=np.stack([ndimage.uniform_filter(a,3),ndimage.maximum_filter(abs(a),3)],axis=-1)
            for flattened in (False,True):
                actual=self.api.vectorized_filter_multi(a,multi,2,size=3,flat_output=flattened,batch_size=3)
                shape=(a.size,2) if flattened else (*a.shape,2)
                np.testing.assert_allclose(actual,expected.reshape(shape,order='F'),rtol=3e-11,atol=3e-12)
        actual=self.api.vectorized_filter(x,lambda w,axis:np.mean(w,axis=axis)*(1+2j),size=3,complex_output=True)
        np.testing.assert_allclose(actual,ndimage.uniform_filter(x,3)*(1+2j),rtol=3e-11,atol=3e-12)
        actual=self.api.vectorized_filter(x+1j*x,lambda w,axis:np.mean(abs(w),axis=axis),size=3,complex_output=False)
        np.testing.assert_allclose(actual,ndimage.uniform_filter(abs(x+1j*x),3),rtol=3e-11,atol=3e-12)
        high=np.array([1.,3.]).reshape((2,)+(1,)*14)
        actual=self.api.vectorized_filter_multi(high,lambda w,axis:np.vstack([np.mean(w,axis=axis),np.max(w,axis=axis)]),
            2,size=1,axes=(0,))
        self.assertEqual(actual.shape,(*high.shape,2))
        np.testing.assert_array_equal(actual[...,0],high);np.testing.assert_array_equal(actual[...,1],high)
        volume=np.arange(60.).reshape(3,4,5)/7
        foot=np.array([[1,0,1],[1,1,0]],bool)
        weights=np.arange(1.,np.count_nonzero(foot)+1)
        windows=np.lib.stride_tricks.sliding_window_view(volume,foot.shape,axis=(2,0))[...,foot]
        def ordered(windows,axis):return np.sum(windows*weights[:,None],axis=axis)
        actual=self.api.vectorized_filter(volume,ordered,footprint=foot,axes=(2,0),
            size=[9,8,7,6],mode='valid',batch_size=2)
        np.testing.assert_allclose(actual,np.sum(windows*weights,axis=-1),rtol=3e-11,atol=3e-12)
        actual=self.api.generic_filter(volume,np.mean,footprint=foot,axes=(2,0),mode='wrap')
        np.testing.assert_allclose(actual,ndimage.generic_filter(volume,np.mean,
            footprint=foot,axes=(2,0),mode='wrap'),rtol=3e-11,atol=3e-12)

    def test_numpy_fourier_real_fft_axis_and_invalid_calls(self):
        x=np.fft.rfftn(np.arange(30.).reshape(5,6)/9)
        for name,parameter in (('fourier_gaussian',(.7,1.1)),('fourier_uniform',(2.,3.)),
                               ('fourier_shift',(.25,-.3)),('fourier_ellipsoid',(2.,3.))):
            np.testing.assert_allclose(getattr(self.api,name)(x,parameter,n=6,axis=-1),
                getattr(ndimage,name)(x,parameter,n=6,axis=-1),rtol=3e-11,atol=3e-12)
        for call in (lambda:self.api.gaussian_filter(np.ones((2,3)),[1.,2.,3.]),
                     lambda:self.api.grey_dilation(np.ones((2,3))),
                     lambda:self.api.generic_filter(np.ones((2,3)),None,size=3),
                     lambda:self.api.vectorized_filter(np.ones((2,3)),np.mean,size=4,mode='valid'),
                     lambda:self.api.median_filter(np.ones((2,3)),size=3,axes=(0,0))):
            with self.assertRaises((TypeError,ValueError)):call()

    def test_strict_c_cpp_clients_and_packed_operator_context(self):
        if not shutil.which('gcc'):self.skipTest('GCC required')
        def parameters(group,symbol):
            header=(ROOT/'include'/('scifort_generated_'+group+'.h')).read_text()
            return re.findall(r'\barg_(\w+)\b',re.search(r'void '+symbol+r'\(([^;]+)\);',header)[1])
        gaussian='scifort_ndimage_gaussian_gaussian1d_real'
        gp=parameters('ndimage_gaussian',gaussian)
        gv=dict(n_x='4',n_y='4',rank_x='1',rank_y='1',x_shape='line_shape',y_shape='line_out_shape',
            x='x',y='y',sigma='.7',axis='1',has_order='1',order='0',has_mode='1',mode='0',
            has_cval='1',cval='0.',has_truncate='1',truncate='4.',has_radius='1',radius='0',status='&status')
        def gc(**changes):
            v=dict(gv,**changes);return gaussian+'('+','.join(v[n] for n in gp)+');'
        derivative='scifort_ndimage_generic_generic_gradient_magnitude_real'
        dp=parameters('ndimage_generic',derivative)
        dv=dict(n_x='4',n_y='4',rank_x='2',rank_y='2',x_shape='image_shape',y_shape='image_out_shape',
            n_axes1='0',n_modes1='0',x='x',y='y',derivative='operator_map',derivative_context='&ctx',
            has_mode='0',mode='0',has_cval='0',cval='0.',has_axes='0',axes='unused',
            has_modes='0',modes='unused',status='&status')
        dc=derivative+'('+','.join(dv[n] for n in dp)+');'
        grey='scifort_ndimage_grey_grey_dilation'
        yp=parameters('ndimage_grey',grey)
        yv=dict(n_x='4',n_y='4',rank_x='2',rank_y='2',x_shape='image_shape',
            y_shape='image_out_shape',x='x',y='y',status='&status',n_sizes1='0',
            n_footprint='0',n_structure='1',n_origin1='0',n_axes1='0',n_modes1='0',
            rank_footprint='0',rank_structure='2',footprint_shape='unused',
            structure_shape='stencil_shape',has_sizes='0',sizes='unused',has_footprint='0',
            footprint='bad_foot',has_mode='0',mode='0',has_cval='0',cval='0.',
            has_structure='1',structure='height',has_origin='0',origin='bad_origin',
            has_axes='0',axes='unused',has_modes='0',modes='unused')
        def grey_call(**changes):
            values=dict(yv,**changes)
            return grey+'('+','.join(values[n] for n in yp)+');'
        failures=[grey_call(has_footprint='1',rank_footprint='1',n_footprint='1',footprint_shape='stencil_shape'),
            grey_call(has_footprint='1',rank_footprint='2',n_footprint='1',footprint_shape='stencil_shape'),
            grey_call(has_structure='2'),grey_call(n_structure='0')]
        protected=''.join(call+'\n if(status!=9)return 12;\n'
            ' for(int i=0;i<4;i++)if(y[i]!=73)return 13;\n' for call in failures)
        includes='\n'.join('#include "scifort_generated_'+g+'.h"' for g in GROUPS)
        text=includes+'''
#include <math.h>
struct Context{int calls,fail;};
static int operator_map(int nr,const int *shape,int nx,const double *x,
 int na,const int *axis,int ns,const int *outshape,int ny,double *y,
 int nm,const int *mode,int nf,const double *fill,void *context){
 struct Context *ctx=(struct Context *)context;ctx->calls++;
 if(ctx->fail){y[0]=777;return 19;}
 if(nr!=2 || ns!=2 || shape[0]!=2 || shape[1]!=2 || outshape[0]!=2 || outshape[1]!=2)return 20;
 if(nx!=4 || ny!=4 || na!=1 || nm!=1 || nf!=1 || mode[0]!=0 || fill[0]!=0)return 21;
 if(axis[0]!=ctx->calls)return 22;
 for(int i=0;i<ny;i++)y[i]=(axis[0]+1)*x[i];
 return 0;
}
int main(void){int status,line_shape[1]={4},line_out_shape[1]={4};
 int image_shape[2]={2,2},image_out_shape[2]={2,2},unused[1]={0};
 int stencil_shape[2]={1,1},bad_foot[1]={2},bad_origin[2]={1,0};
 double height[1]={.5};
 double x[4]={1,2,3,4},y[4];struct Context ctx={0,0};
'''+gc()+'''
 if(status)return 1;
 for(int i=0;i<4;i++)if(y[i]!=x[i])return 2;
 for(int i=0;i<4;i++)y[i]=73;
'''+gc(axis='0')+'''
 if(status!=1)return 3;
 for(int i=0;i<4;i++)if(y[i]!=73)return 4;
'''+gc(mode='99')+'''
 if(status!=9)return 5;
 for(int i=0;i<4;i++)if(y[i]!=73)return 6;
'''+dc+'''
 if(status || ctx.calls!=2)return 7;
 for(int i=0;i<4;i++)if(fabs(y[i]-sqrt(13.)*x[i])>1e-12)return 8;
 ctx.calls=0;ctx.fail=1;for(int i=0;i<4;i++)y[i]=73;
'''+dc+'''
 if(status!=8 || ctx.calls!=1)return 9;
 for(int i=0;i<4;i++)if(y[i]!=73)return 10;
'''+grey_call()+'''
 if(status)return 11;
 for(int i=0;i<4;i++)if(y[i]!=x[i]+.5)return 14;
 for(int i=0;i<4;i++)y[i]=73;
'''+protected+grey_call(has_origin='1',n_origin1='2')+'''
 if(status!=1)return 15;
 for(int i=0;i<4;i++)if(y[i]!=73)return 16;
 return 0;
}
'''
        source=self.folder/'image_client.c';source.write_text(text,encoding='ascii')
        for compiler,standard in (('gcc','c11'),('g++','c++11')):
            if not shutil.which(compiler):continue
            executable=self.folder/(compiler+'_image_client.exe')
            fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                '-I',ROOT/'include',source,self.path,'-lm','-o',executable],cwd=self.folder)
            fixture.run([executable],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main()
