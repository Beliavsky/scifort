# SPDX-License-Identifier: MIT
"""Reviewed scalar solver calls and independent native result-record references."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Case:
    group: str
    name: str
    args: tuple
    kwargs: tuple
    native: str
    record: str


ROOT_FIELDS = ('status', 'root', 'iterations', 'function_calls', 'converged')
MINIMUM_FIELDS = ('status', 'x', 'fun', 'iterations', 'function_calls', 'success')
RECORDS = (
    ('root_result', 'r_root', ROOT_FIELDS),
    ('bracket_root_result', 'r_root_bracket',
     ('status', 'xl', 'xr', 'fl', 'fr', 'nfev', 'nit', 'success')),
    ('minimize_result', 'r_minimum', MINIMUM_FIELDS),
    ('bracket_result', 'r_bracket',
     ('status', 'xa', 'xb', 'xc', 'fa', 'fb', 'fc', 'function_calls', 'iterations', 'success')),
    ('bracket_minimum_result', 'r_minimum_bracket',
     ('status', 'xl', 'xm', 'xr', 'fl', 'fm', 'fr', 'nit', 'nfev', 'success')),
)


def cases():
    result = []
    def add(group, name, args, kwargs, native, record):
        result.append(Case(group, name, tuple(args), tuple(kwargs.items()), native, record))
    def root(name, args, kwargs, native, record='root_result'):
        add('scalar_roots', name, args, kwargs, native, record)
    def minimum(name, args, kwargs, native, record='minimize_result'):
        add('scalar_minimize', name, args, kwargs, native, record)
    root('root_scalar', ('f',), {'bracket': (0.,2.)}, 'root_scalar(f,bracket=[0._dp,2._dp])')
    for name in ('bisect','brentq','brenth','ridder','toms748'):
        root(name, ('f',0.,2.), {}, name+'(f,0._dp,2._dp)')
    root('newton', ('f',1.), {'fprime':'fp'}, 'newton(f,1._dp,fprime=fp)')
    root('bracket_root', ('f',0.), {}, 'bracket_root(f,0._dp)', 'bracket_root_result')
    minimum('minimize_scalar', ('objective',), {}, 'minimize_scalar(objective)')
    minimum('bounded', ('objective',-2.,3.), {}, 'bounded(objective,-2._dp,3._dp)')
    for name in ('brent','golden','bracket'):
        minimum(name, ('objective',), {}, name+'(objective)',
                'bracket_result' if name=='bracket' else 'minimize_result')
    minimum('bracket_minimum', ('objective',0.), {}, 'bracket_minimum(objective,0._dp)',
            'bracket_minimum_result')
    for method in ('bisect','brentq','brenth','ridder','toms748'):
        root('root_scalar', ('f',), {'method':method,'bracket':(0.,2.),'maxiter':100},
             "root_scalar(f,method='"+method+"',bracket=[0._dp,2._dp],maxiter=100)")
    root('root_scalar', ('f',), {'x0':1.,'fprime':'fp','fprime2':'fpp'},
         'root_scalar(f,x0=1._dp,fprime=fp,fprime2=fpp)')
    root('root_scalar', ('f',), {'x0':1.,'fprime2':'fpp'},
         'root_scalar(f,x0=1._dp,fprime2=fpp)')
    root('newton', ('f',1.), {'fprime':'fp','fprime2':'fpp'},
         'newton(f,1._dp,fprime=fp,fprime2=fpp)')
    root('newton', ('f',1.), {'x1':2.}, 'newton(f,1._dp,x1=2._dp)')
    root('newton', ('f',1.), {'fprime':'fp','tol':1.e-12,'rtol':1.e-12,'maxiter':40},
         'newton(f,1._dp,fprime=fp,tol=1.e-12_dp,rtol=1.e-12_dp,maxiter=40)')
    root('root_scalar', ('f',), {'method':'newton','x0':1.},
         "root_scalar(f,method='newton',x0=1._dp)")
    root('root_scalar', ('f',), {'method':'secant','x0':1.,'x1':2.},
         "root_scalar(f,method='secant',x0=1._dp,x1=2._dp)")
    root('root_scalar', ('f',), {}, 'root_scalar(f)')
    root('root_scalar', ('f',), {'bracket':()}, 'root_scalar(f,bracket=[real(dp)::])')
    root('root_scalar', ('f',), {'bracket':(0.,)}, 'root_scalar(f,bracket=[0._dp])')
    root('root_scalar', ('f',), {'bracket':(0.,2.,100.)},
         'root_scalar(f,bracket=[0._dp,2._dp,100._dp])')
    root('brentq', ('f',2.,3.), {}, 'brentq(f,2._dp,3._dp)')
    root('brentq', ('nonfinite',0.,2.), {}, 'brentq(nonfinite,0._dp,2._dp)')
    root('root_scalar', ('nonfinite',), {'bracket':(0.,2.)},
         'root_scalar(nonfinite,bracket=[0._dp,2._dp])')
    root('bisect', ('f',0.,2.), {'maxiter':1}, 'bisect(f,0._dp,2._dp,maxiter=1)')
    root('toms748', ('f',0.,2.), {'k':2,'xtol':1.e-10,'rtol':1.e-12},
         'toms748(f,0._dp,2._dp,k=2,xtol=1.e-10_dp,rtol=1.e-12_dp)')
    root('bracket_root', ('f',0.), {'xr0':.25,'xmin':-1.,'xmax':.5,'factor':1.5,'maxiter':5},
         'bracket_root(f,0._dp,xr0=.25_dp,xmin=-1._dp,xmax=.5_dp,factor=1.5_dp,maxiter=5)',
         'bracket_root_result')
    for method in ('brent','golden'):
        minimum('minimize_scalar', ('objective',), {'method':method,'bracket':(0.,1.,3.)},
                "minimize_scalar(objective,method='"+method+"',bracket=[0._dp,1._dp,3._dp])")
    minimum('minimize_scalar', ('objective',), {'method':'bounded','bounds':(-2.,3.),'xatol':1.e-8},
            "minimize_scalar(objective,method='bounded',bounds=[-2._dp,3._dp],xatol=1.e-8_dp)")
    minimum('minimize_scalar', ('objective',), {'bounds':(0.,)},
            'minimize_scalar(objective,bounds=[0._dp])')
    minimum('minimize_scalar', ('objective',), {'method':'brent','bounds':(-2.,3.)},
            "minimize_scalar(objective,method='brent',bounds=[-2._dp,3._dp])")
    minimum('brent', ('objective',), {'bracket':(0.,)}, 'brent(objective,bracket=[0._dp])')
    minimum('bounded', ('objective',-2.,3.), {'maxiter':1},
            'bounded(objective,-2._dp,3._dp,maxiter=1)')
    minimum('bounded', ('nonfinite',-2.,3.), {}, 'bounded(nonfinite,-2._dp,3._dp)')
    minimum('bracket', ('objective',), {'xa':0.,'xb':1.,'maxiter':0},
            'bracket(objective,xa=0._dp,xb=1._dp,maxiter=0)', 'bracket_result')
    minimum('bracket_minimum', ('objective',0.), {'xmin':-.5,'xmax':.5,'maxiter':5},
            'bracket_minimum(objective,0._dp,xmin=-.5_dp,xmax=.5_dp,maxiter=5)',
            'bracket_minimum_result')
    return tuple(result)


def reference_source(rows):
    records = {name:(variable,fields) for name,variable,fields in RECORDS}
    roots = sorted({row.name for row in rows if row.group=='scalar_roots'})
    minima = sorted({row.name for row in rows if row.group=='scalar_minimize'})
    lines = ['! SPDX-License-Identifier: MIT','module scalar_solver_reference_module',
        'use iso_c_binding,only:c_int,c_double,c_char', 'use scifort_kinds,only:dp',
        'use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan',
        'use scifort_optimize_root_scalar,only: '+', '.join(roots+['root_result','bracket_root_result']),
        'use scifort_optimize_minimize_scalar,only: '+', '.join(minima+[
            'minimize_result','bracket_result','bracket_minimum_result']),
        'implicit none','contains',
        'subroutine solver_reference(id,n,values,used,flag,method,status) bind(c)',
        ' integer(c_int),value,intent(in) :: id !! reviewed case identifier',
        ' integer(c_int),value,intent(in) :: n !! output capacity, >=10',
        ' real(c_double),intent(out) :: values(n) !! numeric result fields',
        ' integer(c_int),intent(out) :: used !! used numeric result length',
        ' character(c_char),intent(out) :: flag(32) !! native result label bytes',
        ' character(c_char),intent(out) :: method(16) !! native method label bytes',
        ' integer(c_int),intent(out) :: status !! reference transport status',
        ' integer :: i',
        *[' type('+name+') :: '+variable for name,variable,_ in RECORDS],
        ' values=0',' used=0'," flag=' '"," method=' '",' status=9',
        ' if(n<10)return',' select case(id)']
    for index,row in enumerate(rows):
        variable,fields = records[row.record]
        expressions = ['merge(1._dp,0._dp,'+variable+'%'+field+')' if field in ('success','converged')
                       else 'real('+variable+'%'+field+',dp)' for field in fields]
        lines += [' case('+str(index)+')', '  '+variable+'='+row.native,
                  '  used='+str(len(fields))]
        for i,expression in enumerate(expressions,1):
            lines.append('  values('+str(i)+')='+expression)
        if row.record in ('root_result','minimize_result'):
            lines += ['  do i=1,32','   flag(i)='+variable+'%flag(i:i)','  end do',
                      '  do i=1,16','   method(i)='+variable+'%method(i:i)','  end do']
    lines += [' case default','  return',' end select',' status=0','end subroutine',
        'pure function f(x) result(value)',
        ' real(dp),intent(in) :: x !! scalar evaluation point',
        ' real(dp) :: value !! quadratic residual',' value=x*x-2._dp','end function',
        'pure function fp(x) result(value)',
        ' real(dp),intent(in) :: x !! scalar evaluation point',
        ' real(dp) :: value !! first derivative',' value=2*x','end function',
        'pure function fpp(x) result(value)',
        ' real(dp),intent(in) :: x !! scalar evaluation point',
        ' real(dp) :: value !! second derivative',' value=2._dp+0*x','end function',
        'pure function objective(x) result(value)',
        ' real(dp),intent(in) :: x !! scalar evaluation point',
        ' real(dp) :: value !! objective value',' value=(x-1.25_dp)**2+3._dp','end function',
        'pure function nonfinite(x) result(value)',
        ' real(dp),intent(in) :: x !! kind reference for a nonfinite objective',
        ' real(dp) :: value !! deliberate quiet NaN',
        ' value=ieee_value(x,ieee_quiet_nan)','end function',
        'end module']
    # Wrap ONLY lists without changing the reference expressions.
    wrapped=[]
    for line in lines:
        if line.startswith('use ') and len(line)>100:
            prefix,names=line.split('only: ',1)
            wrapped.append(prefix+'only: &')
            tokens=names.split(', ')
            wrapped.extend(' '+token+(', &' if i<len(tokens)-1 else '') for i,token in enumerate(tokens))
        else:
            wrapped.append(line)
    return '\n'.join(wrapped)+'\n'
