# SPDX-License-Identifier: MIT
"""Reviewed bracketing options and independent direct-native record calls."""
from dataclasses import dataclass
import numpy as np


FIELDS={'bracket_root':('xl','xr','fl','fr','nfev','nit','status','success'),
        'bracket_minimum':('xl','xm','xr','fl','fm','fr','nit','nfev','status','success')}


@dataclass
class Case:
    method:str
    points:np.ndarray
    options:dict


def cases():
    result=[]
    for method in FIELDS:
        def add(points,**options):result.append(Case(method,np.asarray(points,dtype=float),options))
        grid=np.arange(-3.,3.).reshape((2,3),order='F')
        add([-3.,-1.,0.,1.,3.])
        add(0.)
        add(grid)
        add(grid.reshape((2,3)+(1,)*13,order='F'))
        add(np.zeros((1,)*16))
        add(grid,xr0=6.)
        add(grid,xr0=np.array([2.,4.,6.]))
        add(grid,xmin=np.array([[-5.],[-4.]]),xmax=np.array([0.,2.,5.]))
        add([-10.,10.],factor=3.,maxiter=1)
        add([-10.,10.],maxiter=0)
        add(grid,factor=1.)
        add(grid,factor=np.nan)
        add(grid,maxiter=-1)
        add([np.nan,np.inf,-np.inf,0.])
        add(grid,xmin=-np.inf,xmax=np.inf)
        add(grid,xr0=np.array([3.,4.]))
        add(np.empty(0))
        add(np.empty((2,0,3)))
        add(np.empty((2,0,3)),xr0=np.empty((2,0,3)))
        if method=='bracket_minimum':
            add(grid,xl0=-6.,xr0=6.)
            add(grid,xl0=np.array([[-5.],[-4.]]),xr0=np.array([3.,4.,6.]))
    return result


def real(value):
    if np.isnan(value):return 'ieee_value(0._dp,ieee_quiet_nan)'
    if np.isposinf(value):return 'ieee_value(0._dp,ieee_positive_inf)'
    if np.isneginf(value):return 'ieee_value(0._dp,ieee_negative_inf)'
    return repr(float(value)).replace('e','e')+'_dp'


def array(value):
    value=np.asarray(value)
    if value.ndim==0:return real(value.item())
    flat='[real(dp)::'+','.join(real(v) for v in value.ravel(order='F'))+']'
    if value.ndim==1:return flat
    return 'reshape('+flat+',['+','.join(map(str,value.shape))+'])'


def reference_source(rows):
    lines=['! SPDX-License-Identifier: MIT','module elementwise_bracketing_reference',
        'use iso_c_binding,only:c_int,c_double','use scifort_kinds,only:dp',
        'use, intrinsic::ieee_arithmetic,only:ieee_value,ieee_quiet_nan,ieee_positive_inf,ieee_negative_inf',
        'use scifort_optimize_root_scalar,only:bracket_root_batch,bracket_root_result',
        'use scifort_optimize_minimize_scalar,only:bracket_minimum_batch,bracket_minimum_result',
        'implicit none','private','public::reference','contains',
        'recursive subroutine reference(id,capacity,values,used,status) bind(c,name="bracketing_reference")',
        'integer(c_int),value,intent(in)::id,capacity !! case index and row capacity',
        'real(c_double),intent(out)::values(capacity,10) !! packed native numeric fields',
        'integer(c_int),intent(out)::used,status !! returned row count and fixture transport status',
        'type(bracket_root_result),allocatable::roots(:)',
        'type(bracket_minimum_result),allocatable::mins(:)',
        'values=0','used=0','status=9','select case(id)']
    for index,row in enumerate(rows):
        root=row.method=='bracket_root';record='roots' if root else 'mins'
        shape='[integer::'+','.join(map(str,row.points.shape))+']'
        points=array(row.points.ravel(order='F'))
        options=['res='+record]+[key+'='+str(int(value)) if key=='maxiter' else key+'='+array(value)
                                 for key,value in row.options.items()]
        lines+=['case('+str(index)+')',
            'call '+row.method+'_batch('+('root_f' if root else 'minimum_f')+', &',
            '    '+points+', '+shape+', &']
        lines+=['    '+value+(', &' if i<len(options)-1 else ')') for i,value in enumerate(options)]
        lines+=['used=size('+record+')','if(capacity<used)return']
        for column,field in enumerate(FIELDS[row.method],1):
            member=record+'%'+field
            if field=='success':member='merge(1,0,'+member+')'
            lines+=['values(:used,'+str(column)+')=real('+member+',c_double)']
        lines+=['status=0']
    lines+=['end select','end subroutine',
        'recursive function root_f(x) result(y)',
        'real(dp),intent(in)::x !! scalar evaluation point','real(dp)::y','y=x-2._dp','end function',
        'recursive function minimum_f(x) result(y)',
        'real(dp),intent(in)::x !! scalar evaluation point','real(dp)::y','y=(x-2._dp)**2','end function',
        'end module']
    # The integration fixture can use long expression lines without changing library flags.
    return '\n'.join(lines)+'\n'
