# SPDX-License-Identifier: MIT
"""SciFort layouts and dtype selection above generated structured-matrix calls."""
import numpy as np


STRUCTURED_GROUPS = (
    'matrix_hilbert_real',
    'matrix_hilbert_i64',
    'matrix_pascal_real',
    'matrix_pascal_i64',
    'matrix_hadamard_i32',
    'matrix_hadamard_i64',
    'matrix_hadamard_real',
    'matrix_hadamard_complex',
    'matrix_dft',
    'matrix_companion_real',
    'matrix_fiedler_real',
    'matrix_companion_real_batch',
    'matrix_fiedler_real_batch',
    'matrix_companion_complex',
    'matrix_fiedler_complex',
    'matrix_companion_complex_batch',
    'matrix_fiedler_complex_batch',
    'matrix_companion_integer',
    'matrix_fiedler_integer',
    'matrix_companion_integer_batch',
    'matrix_fiedler_integer_batch',
    'matrix_hankel_rr',
    'matrix_circulant_real',
    'matrix_circulant_real_matrix',
    'matrix_hankel_rc',
    'matrix_circulant_rc',
    'matrix_circulant_rc_matrix',
    'matrix_hankel_cr',
    'matrix_circulant_cr',
    'matrix_circulant_cr_matrix',
    'matrix_hankel_cc',
    'matrix_circulant_complex',
    'matrix_circulant_complex_matrix',
    'matrix_leslie_rr',
    'matrix_leslie_rc',
    'matrix_leslie_cr',
    'matrix_leslie_cc',
    'matrix_leslie_i32',
    'matrix_leslie_i64',
    'matrix_leslie_rr_batch',
    'matrix_leslie_rc_batch',
    'matrix_leslie_cr_batch',
    'matrix_leslie_cc_batch',
    'matrix_helmert',
    'matrix_convolution_real',
    'matrix_convolution_real_batch',
    'matrix_convolution_complex',
    'matrix_convolution_complex_batch',
    'matrix_convolution_integer',
    'matrix_convolution_integer_batch',
    'matrix_mm_toeplitz_rr',
    'matrix_mm_toeplitz_rr_matrix',
    'matrix_mm_toeplitz_rc',
    'matrix_mm_toeplitz_rc_matrix',
    'matrix_mm_toeplitz_cr',
    'matrix_mm_toeplitz_cr_matrix',
    'matrix_mm_toeplitz_cc',
    'matrix_mm_toeplitz_cc_matrix',
    'matrix_mm_hankel_rr',
    'matrix_mm_hankel_rr_matrix',
    'matrix_mm_hankel_rc',
    'matrix_mm_hankel_rc_matrix',
    'matrix_mm_hankel_cr',
    'matrix_mm_hankel_cr_matrix',
    'matrix_mm_hankel_cc',
    'matrix_mm_hankel_cc_matrix',
    'matrix_mm_conv_rr',
    'matrix_mm_conv_rr_matrix',
    'matrix_mm_conv_rc',
    'matrix_mm_conv_rc_matrix',
    'matrix_mm_conv_cr',
    'matrix_mm_conv_cr_matrix',
    'matrix_mm_conv_cc',
    'matrix_mm_conv_cc_matrix',
    'matrix_convolution_geometry',
)


class StructuredMatrices:
    """Convenience methods using the owning LinearAlgebra instance's generated groups."""

    def _structure_call(self,group,method,**values):
        return self._checked(getattr(self._decompositions[group],method)(**values))

    def _structure_array(self,value,name,ranks=(1,)):
        value=np.asarray(value)
        if value.ndim not in ranks:raise ValueError(f'{name} must have rank in {ranks}')
        return self._matrix_numeric(value,name,value.ndim)

    @staticmethod
    def _structure_separate(**arrays):
        result={}
        for name,value in arrays.items():
            if value is not None and any(prior is not None and np.may_share_memory(value,prior)
                                         for prior in result.values()):value=value.copy()
            result[name]=value
        return result

    @staticmethod
    def _structure_category(a,integer=False):
        return 'complex' if np.iscomplexobj(a) else 'integer' if integer and a.dtype.kind in 'iu' else 'real'

    def hilbert(self,n):
        """Return the native binary64 Hilbert matrix, including order zero."""
        return self._structure_call('matrix_hilbert_real','hilbert',n=n)['h']

    def invhilbert(self,n,exact=False):
        """Return the native inverse Hilbert matrix; exact=True selects bounded int64."""
        return self._structure_call('matrix_hilbert_i64' if exact else 'matrix_hilbert_real','invhilbert',n=n)['h']

    def pascal(self,n,kind='symmetric',exact=True):
        """Return a native Pascal matrix; exact results use signed int64."""
        return self._structure_call('matrix_pascal_i64' if exact else 'matrix_pascal_real',
                                    'pascal',n=n,kind=kind)['p']

    def invpascal(self,n,kind='symmetric',exact=True):
        """Return a native inverse Pascal matrix, reporting int64 overflow."""
        return self._structure_call('matrix_pascal_i64' if exact else 'matrix_pascal_real',
                                    'invpascal',n=n,kind=kind)['p']

    def hadamard(self,n,dtype=np.int64):
        """Return a Sylvester Hadamard matrix in a native supported output dtype."""
        dtype=np.dtype(dtype)
        names={np.dtype(np.int32):'i32',np.dtype(np.int64):'i64',
               np.dtype(np.float64):'real',np.dtype(np.complex128):'complex'}
        if dtype not in names:raise TypeError('dtype must be int32, int64, float64 or complex128')
        return self._structure_call('matrix_hadamard_'+names[dtype],'hadamard',n=n)['h']

    def dft(self,n,scale=None):
        """Return the explicit native complex DFT matrix with optional normalization."""
        return self._structure_call('matrix_dft','dft',n=n,scale='none' if scale is None else scale)['a']

    def _companion(self,name,a):
        a=self._structure_array(a,'a',(1,2))
        group='matrix_companion_'+self._structure_category(a,integer=True)+('_batch' if a.ndim==2 else '')
        return self._structure_call(group,name,a=a,degree=max(a.shape[-1]-1,0))['c']

    def companion(self,a):
        """Return companion matrices; native batches have shape (batch,coefficients)."""
        return self._companion('companion',a)

    def fiedler_companion(self,a):
        """Return native Fiedler companion matrices, including leading batches."""
        return self._companion('fiedler_companion',a)

    def fiedler(self,a):
        """Return native pairwise absolute distances; integer routes use C int."""
        a=self._structure_array(a,'a',(1,2))
        group='matrix_fiedler_'+self._structure_category(a,integer=True)+('_batch' if a.ndim==2 else '')
        return self._structure_call(group,'fiedler',a=a)['f']

    def hankel(self,c,r=None):
        """Construct a rectangular Hankel matrix; absent last-row values give a zero tail."""
        c=self._structure_array(c,'c');r=None if r is None else self._structure_array(r,'r')
        pair=('c' if np.iscomplexobj(c) else 'r')+('c' if np.iscomplexobj(c if r is None else r) else 'r')
        arrays=self._structure_separate(c=c,r=r)
        return self._structure_call('matrix_hankel_'+pair,'hankel',**arrays,m=c.size if r is None else r.size)['h']

    def circulant(self,c):
        """Construct the native circulant matrix with the supplied first column."""
        c=self._structure_array(c,'c')
        return self._structure_call('matrix_circulant_'+self._structure_category(c),'circulant',c=c)['a']

    @staticmethod
    def _structure_axis(axis,rank):
        if isinstance(axis,(bool,np.bool_)) or not isinstance(axis,(int,np.integer)):
            raise TypeError('axis must be an integer')
        if not -rank<=axis<rank:raise ValueError('axis is out of range')
        return int(axis)%rank

    def solve_circulant(self,c,b,singular='raise',tol=None,baxis=0,outaxis=0,*,check_finite=True):
        """Solve native circulant systems; Python matrix axes are zero-based."""
        c=self._structure_array(c,'c');b=self._structure_array(b,'b',(1,2))
        ba=self._structure_axis(baxis,b.ndim);oa=self._structure_axis(outaxis,b.ndim)
        pair=('c' if np.iscomplexobj(c) else 'r')+('c' if np.iscomplexobj(b) else 'r')
        group='matrix_circulant_'+{'rr':'real','cc':'complex'}.get(pair,pair)
        if b.ndim==2:group+='_matrix'
        options=dict(singular=singular,tol=tol,check_finite=check_finite)
        if b.ndim==2:
            nrhs=b.shape[1-ba]
            options.update(baxis=ba+1,outaxis=oa+1,x0=c.size if oa==0 else nrhs,
                           x1=nrhs if oa==0 else c.size)
        arrays=self._structure_separate(c=c,b=b)
        return self._structure_call(group,'solve_circulant',**arrays,**options)['x']

    def leslie(self,f,s):
        """Return native Leslie matrices; leading singleton input batches may broadcast."""
        f=self._structure_array(f,'f',(1,2));s=self._structure_array(s,'s',(1,2))
        batch=f.ndim==2 or s.ndim==2
        options={}
        if batch:
            if f.ndim==1:f=f[None,:]
            if s.ndim==1:s=s[None,:]
            category=('c' if np.iscomplexobj(f) else 'r')+('c' if np.iscomplexobj(s) else 'r')
            options['batch']=max(f.shape[0],s.shape[0])
        elif f.dtype.kind in 'iu' and s.dtype.kind in 'iu':
            dtype=np.result_type(f.dtype,s.dtype)
            category='i32' if dtype.kind=='i' and dtype.itemsize<=4 else 'i64'
        else:category=('c' if np.iscomplexobj(f) else 'r')+('c' if np.iscomplexobj(s) else 'r')
        arrays=self._structure_separate(f=f,s=s)
        return self._structure_call('matrix_leslie_'+category+('_batch' if batch else ''),
                                    'leslie',**arrays,**options)['a']

    def helmert(self,n,full=False):
        """Return native orthonormal Helmert contrasts, optionally including the mean row."""
        # Geometry only: the native procedure validates order and constructs values.
        if isinstance(n,(bool,np.bool_)) or not isinstance(n,(int,np.integer)):
            raise TypeError('n must be an integer')
        return self._structure_call('matrix_helmert','helmert',n=n,full=full,
                                    rows=max(int(n)-(0 if full else 1),0))['h']

    def convolution_matrix_rows(self,m,n,mode='full'):
        """SciFort extension: read native convolution output geometry."""
        return self._structure_call('matrix_convolution_geometry','convolution_rows',m=m,n=n,mode=mode)['rows']

    def convolution_matrix(self,a,n,mode='full'):
        """Construct native convolution matrices, including leading kernel batches."""
        a=self._structure_array(a,'a',(1,2))
        rows=self.convolution_matrix_rows(a.shape[-1],n,mode)
        group='matrix_convolution_'+self._structure_category(a,integer=True)+('_batch' if a.ndim==2 else '')
        return self._structure_call(group,'convolution_matrix',a=a,rows=rows,cols=n,mode=mode)['matrix']

    def _structure_product(self,family,c_or_cr,x,check_finite):
        c,r=c_or_cr if isinstance(c_or_cr,tuple) and len(c_or_cr)==2 else (c_or_cr,None)
        c=self._structure_array(c,'c');r=None if r is None else self._structure_array(r,'r')
        x=self._structure_array(x,'x',(1,2))
        complex_coeff=np.iscomplexobj(c) or r is not None and np.iscomplexobj(r)
        if complex_coeff:
            c=np.asarray(c,dtype=np.complex128)
            if r is not None:r=np.asarray(r,dtype=np.complex128)
        pair=('c' if complex_coeff else 'r')+('c' if np.iscomplexobj(x) else 'r')
        group='matrix_mm_'+family+'_'+pair+('_matrix' if x.ndim==2 else '')
        arrays=self._structure_separate(c=c,r=r,x=x)
        return self._structure_call(group,'matmul_'+family,**arrays,check_finite=check_finite)['y']

    def matmul_toeplitz(self,c_or_cr,x,check_finite=True):
        """Multiply by a native FFT-based Toeplitz operator without dense construction."""
        return self._structure_product('toeplitz',c_or_cr,x,check_finite)

    def matmul_hankel(self,c_or_cr,x,check_finite=True):
        """SciFort extension: multiply by a native FFT-based Hankel operator."""
        return self._structure_product('hankel',c_or_cr,x,check_finite)

    def matmul_convolution_matrix(self,a,x,mode='full',*,check_finite=True):
        """SciFort extension: multiply by a native convolution operator without dense storage."""
        a=self._structure_array(a,'a');x=self._structure_array(x,'x',(1,2))
        rows=self.convolution_matrix_rows(a.size,x.shape[0],mode)
        pair=('c' if np.iscomplexobj(a) else 'r')+('c' if np.iscomplexobj(x) else 'r')
        group='matrix_mm_conv_'+pair+('_matrix' if x.ndim==2 else '')
        arrays=self._structure_separate(a=a,x=x)
        return self._structure_call(group,'matmul_convolution_matrix',**arrays,rows=rows,
                                    mode=mode,check_finite=check_finite)['y']
