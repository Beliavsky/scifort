# SPDX-License-Identifier: MIT
"""Python shapes and result capacities for generated native LTI interfaces."""
import numpy as np
from ._signal_arrays import numeric
from ._filter_design import _field, _roots, _vector, _scalar, _capacity

STATE_GROUPS=('signal_state_space','signal_tf_normalize','signal_abcd_normalize',
              'signal_cont2discrete','signal_matrix_exp')


def _matrices(values,optional=False):
    if not optional and any(v is None for v in values.values()):
        raise TypeError('state-space matrices must be numeric arrays')
    arrays={n:numeric(np.atleast_2d(v),n,maximum_rank=2) for n,v in values.items() if v is not None}
    dtype=complex if any(np.iscomplexobj(v) for v in arrays.values()) else float
    return {n:np.array(v,dtype=dtype,copy=True) for n,v in arrays.items()}


def _coefficients(b,a,promote=False):
    b=numeric(np.atleast_1d(b),'b',maximum_rank=2);a=_vector(a,'a')
    if promote:
        dtype=complex if np.iscomplexobj(b) or np.iscomplexobj(a) else float
        b=np.array(b,dtype=dtype,copy=True);a=np.array(a,dtype=dtype,copy=True)
    else:b=b.copy();a=a.copy()
    return dict(b=b,a=a)


def _ss_shapes(n,nin,nout):return dict(a=(n,n),b=(n,nin),c=(nout,n),d=(nout,nin))
def _ss_result(out):return tuple(_field(out,n) for n in 'abcd')
def _tf_shapes(n,nout):return dict(b=(nout,n+1),a=(n+1,))


class StateSpace:
    """LTI conversions using caller-independent result arrays and native statuses."""
    def _lti_select(self,group,prefix,values):
        for name,spec in self._design_groups[group]._specs.items():
            if not name.startswith(prefix+'_'):continue
            if all(spec['metadata'][n]['rank']==np.ndim(v) and
                   spec['metadata'][n]['category']==('complex' if np.iscomplexobj(v) else 'real')
                   for n,v in values.items()):return name
        raise TypeError('no native '+prefix+' overload matches these numeric inputs')

    def _lti_call(self,group,name,options,shapes):
        options=dict(options)
        for field,shape in shapes.items():
            for axis,extent in enumerate(shape,1):
                options['n_out_'+field+str(axis)]=_capacity(extent)
        return self._fd_call(group,name,**options)

    def tf2ss(self,b,a):
        """Return A,B,C,D; numerator vectors or output rows use descending powers."""
        values=_coefficients(b,a,promote=True);group='signal_state_space'
        n=max(1,values['a'].size-1);nout=1 if values['b'].ndim==1 else values['b'].shape[0]
        return _ss_result(self._lti_call(group,self._lti_select(group,'tf2ss',values),
            values,_ss_shapes(n,1,nout)))

    def ss2tf(self,a,b,c,d,input=0):
        """Return numerator rows and denominator; input is a zero-based channel."""
        from ._filter_design import _count
        values=_matrices(dict(a=a,b=b,c=c,d=d));group='signal_state_space'
        name=self._lti_select(group,'ss2tf',values)
        shapes=_tf_shapes(values['a'].shape[0],values['c'].shape[0])
        out=self._lti_call(group,name,dict(values,input=_count(input,'input')+1),shapes)
        return _field(out,'b'),_field(out,'a')

    def zpk2ss(self,z,p,k):
        """Return A,B,C,D from real or complex roots and gain; root sets may be empty."""
        values=_roots(z,p,k);group='signal_state_space'
        # Independent native input buffers also permit a caller to reuse root arrays.
        values['z']=values['z'].copy();values['p']=values['p'].copy()
        return _ss_result(self._lti_call(group,self._lti_select(group,'zpk2ss',values),
            values,_ss_shapes(max(1,values['p'].size),1,1)))

    def ss2zpk(self,a,b,c,d,input=0,output=0):
        """Return zeros,poles,gain for zero-based input and output channels."""
        from ._filter_design import _count
        values=_matrices(dict(a=a,b=b,c=c,d=d));group='signal_state_space'
        name=self._lti_select(group,'ss2zpk',values);n=values['a'].shape[0]
        out=self._lti_call(group,name,dict(values,input=_count(input,'input')+1,
            output=_count(output,'output')+1),dict(zeros=(n+1,),poles=(n+1,)))
        return _field(out,'zeros'),_field(out,'poles'),_field(out,'gain')

    def normalize(self,b,a):
        """Return monic denominator and trimmed numerator; vector input stays a vector."""
        values=_coefficients(b,a);group='signal_tf_normalize';b=values['b']
        shape=b.shape if b.ndim==2 else (1,b.size)
        out=self._lti_call(group,self._lti_select(group,'normalize',values),values,
            dict(b=shape,a=(values['a'].size,)))
        numerator=_field(out,'b')
        return (numerator[0] if b.ndim==1 else numerator),_field(out,'a')

    def abcd_normalize(self,a=None,b=None,c=None,d=None):
        """Infer missing matrices; preserve native distinctions between None and empty arrays."""
        values=_matrices(dict(a=a,b=b,c=c,d=d),optional=True);extents={n:v.shape for n,v in values.items()}
        def extent(n,axis):return extents.get(n,(0,0))[axis]
        def first(*sizes):return next((v for v in sizes if v),0)
        n=first(extent('a',0),extent('b',0),extent('c',1))
        nin=first(extent('b',1),extent('d',1));nout=first(extent('c',0),extent('d',0))
        category='complex' if any(np.iscomplexobj(v) for v in values.values()) else 'real'
        return _ss_result(self._lti_call('signal_abcd_normalize','abcd_normalize_'+category,
            values,_ss_shapes(n,nin,nout)))

    def cont2discrete(self,system,dt,method='zoh',alpha=None):
        """Discretize a TF, ZPK or state-space tuple; return the corresponding tuple plus dt."""
        if not isinstance(system,(tuple,list)) or len(system) not in (2,3,4):
            raise ValueError('system must be a TF pair, ZPK triple or state-space quadruple')
        if not isinstance(method,str):raise TypeError('method must be a string')
        if len(system)==4:
            values=_matrices(dict(zip('abcd',system)));prefix='cont2discrete_ss'
            shapes=_ss_shapes(values['a'].shape[0],values['b'].shape[1],values['c'].shape[0])
        elif len(system)==2:
            values=_coefficients(*system,promote=True);prefix='cont2discrete_tf'
            nout=1 if values['b'].ndim==1 else values['b'].shape[0]
            shapes=_tf_shapes(max(1,values['a'].size-1),nout)
        else:
            values=_roots(*system);prefix='cont2discrete_zpk'
            values['z']=values['z'].copy();values['p']=values['p'].copy()
            n=max(1,values['p'].size);shapes=dict(zeros=(n+1,),poles=(n+1,))
        group='signal_cont2discrete';name=self._lti_select(group,prefix,values)
        options=dict(values,dt=_scalar(dt,'dt',real=True),method=method.strip().lower())
        if alpha is not None:options['alpha']=_scalar(alpha,'alpha',real=True)
        out=self._lti_call(group,name,options,shapes)
        if len(system)==4:result=_ss_result(out)
        elif len(system)==2:result=(_field(out,'b'),_field(out,'a'))
        else:result=(_field(out,'zeros'),_field(out,'poles'),_field(out,'gain'))
        return (*result,_field(out,'dt'))

    def matrix_exp_pade(self,a):
        """SciFort extension: return the native complex Pade matrix exponential."""
        a=np.array(numeric(np.atleast_2d(a),'a',maximum_rank=2),dtype=complex,copy=True)
        out=self._fd_call('signal_matrix_exp','matrix_exp_pade',matrix=a,
            n_exp_matrix1=_capacity(a.shape[0]),n_exp_matrix2=_capacity(a.shape[1]))
        result=out['exp_matrix'][:out['exp_matrix_used1'],:out['exp_matrix_used2']].copy()
        return result.real.copy() if np.all(result.imag==0) else result
