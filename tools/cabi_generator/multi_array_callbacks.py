# SPDX-License-Identifier: MIT
"""Reviewed multiple-array callbacks with portable real/complex transport."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURE='arrays_to_arrays'


def is_output(rule):
    return rule.get('signature')==SIGNATURE


def arguments(rule):
    values=rule['arguments']
    if not isinstance(values,list) or not 2<=len(values)<=8:
        raise ValueError('array callbacks need 2..8 reviewed argument records')
    for value in values:
        if (not isinstance(value,dict) or set(value)!={'category','rank','intent'}
                or value['category'] not in ('real','complex')
                or type(value['rank']) is not int or value['rank'] not in (1,2,3)
                or value['intent'] not in ('in','out')):
            raise ValueError('callback arrays require real/complex category, rank 1..3 and in/out intent')
    if {value['intent'] for value in values}!={'in','out'}:
        raise ValueError('array callbacks need both input and output arrays')
    return values


def validate(rule,module,kind):
    values=arguments(rule)
    if type(rule['error_status']) is not int or not 1<=rule['error_status']<=2147483647:
        raise ValueError('array callbacks require positive C error_status')
    bodies=[body for block in walk(module,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for body in block.content if isinstance(body,F.Subroutine_Body)
            and str(body.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('array callback needs a local abstract subroutine')
    prefix,_,args,binding=bodies[0].content[0].items
    if prefix is not None or binding is not None or args is None or len(args.items)!=len(values):
        raise ValueError('array callback requires a non-pure subroutine matching the argument records')
    names=[str(arg).lower() for arg in args.items]
    if len(set(names))!=len(names):raise ValueError('callback argument names must be distinct')
    declared={}
    for declaration in walk(bodies[0],F.Type_Declaration_Stmt):
        dtype,attrs,entities=declaration.items
        attributes={str(a).lower() for a in attrs.items} if attrs else set()
        for entity in entities.items:declared[str(entity.items[0]).lower()]=dtype,attributes,entity
    for name,value in zip(names,values):
        if name not in declared:raise ValueError('explicit callback argument declarations required')
        dtype,attrs,entity=declared[name];shape=entity.items[1]
        if (str(dtype).lower().replace(' ','').replace('kind=','')!=f"{value['category']}({kind})"
                or attrs!={f"intent({value['intent']})"} or any(entity.items[2:])
                or not isinstance(shape,F.Assumed_Shape_Spec_List) or len(shape.items)!=value['rank']
                or any(str(s)!=':' for s in shape.items)):
            raise ValueError('callback declaration disagrees with reviewed array category/rank/intent')


def c_parameters(rule):
    params=[]
    for value in arguments(rule):
        params += ['int']*value['rank']+['const double *' if value['intent']=='in' else 'double *']
    return ', '.join(params+['void *'])


def tag(rule):
    return 'multi'+''.join(v['category'][0]+str(v['rank'])+v['intent'][-1] for v in arguments(rule))


def declaration(signature,function,rule):
    args=[];declarations=[]
    for i,value in enumerate(arguments(rule)):
        name=f'a{i+1}';dims=[f'n{i+1}_{j+1}' for j in range(value['rank'])]
        args.append(','.join(dims+[name]))
        declarations += [f'                integer(c_int), value, intent(in) :: {d} !! logical extent, >=0'
                         for d in dims]
        declarations += [f"                real(c_double), intent({value['intent']}) :: {name}(*) "
                         '!! borrowed elements; complex uses component pairs']
    return ['        abstract interface',f'            function {signature}( &',
            *[f'                {a}, &' for a in args],
            '                context) result(status) bind(c)',
            '                import c_int,c_double,c_ptr','                implicit none',*declarations,
            '                type(c_ptr), value, intent(in) :: context !! borrowed context; may be null',
            '                integer(c_int) :: status','            end function','        end interface',
            f'        procedure({signature}), pointer :: {function}']


def adapter(name,function,rule):
    values=arguments(rule);names=[f'cg_a{i+1}' for i in range(len(values))]
    failure=str(rule['error_status'])+'_c_int';nan='ieee_value(0.0_cg_kind,ieee_quiet_nan)'
    empty=lambda v:nan if v['category']=='real' else f'cmplx({nan},{nan},kind=cg_kind)'
    lines=[f"        recursive subroutine {name}({','.join(names)})"]
    for arg,value in zip(names,values):
        lines += [f"            {value['category']}(cg_kind), intent({value['intent']}) :: "
                  f"{arg}({','.join([':']*value['rank'])}) !! unrestricted array extents"]
    lines += ['            integer(c_int) :: cg_status']
    packed=[(arg,value) for arg,value in zip(names,values) if value['category']=='complex']
    for arg,value in packed:
        lines += [f"            real(c_double), allocatable :: {arg}_pairs({','.join([':']*(value['rank']+1))})"]
    if packed:lines += ['            integer :: cg_allocation_status']
    for arg,value in zip(names,values):
        if value['intent']=='out':lines += [f'            {arg}={empty(value)}']
    lines += ['            if (cg_callback_failure /= 0_c_int) return']
    for arg,value in zip(names,values):
        for axis in (None,*range(1,value['rank']+1)):
            size=f"size({arg},{'' if axis is None else f'dim={axis},'}kind=c_size_t)"
            limit='int(huge(0_c_int),c_size_t)'
            if axis is None and value['category']=='complex':limit+='/2_c_size_t'
            lines += [f'            if ({size} > {limit}) then',
                      f'                cg_callback_failure={failure}','                return','            end if']
    for arg,value in packed:
        dims=','.join(f'size({arg},{i+1})' for i in range(value['rank']))
        section=','.join([':']*value['rank'])
        lines += [f'            allocate({arg}_pairs(2,{dims}),stat=cg_allocation_status)',
                  '            if (cg_allocation_status /= 0) then',
                  f'                cg_callback_failure={failure}','                return','            end if']
        lines += ([f'            {arg}_pairs(1,{section})=real({arg},kind=c_double)',
                   f'            {arg}_pairs(2,{section})=aimag({arg})'] if value['intent']=='in' else
                  [f'            {arg}_pairs={nan}'])
    lines += [f'            cg_status={function}( &']
    for arg,value in zip(names,values):
        dims=','.join(f'size({arg},dim={i+1},kind=c_int)' for i in range(value['rank']))
        lines += [f"                {dims},{arg}{'_pairs' if value['category']=='complex' else ''}, &"]
    lines += [f"                {rule['context']})",'            if (cg_status /= 0_c_int) then',
              f'                cg_callback_failure={failure}']
    for arg,value in zip(names,values):
        if value['intent']=='out':lines += [f'                {arg}={empty(value)}']
    lines += ['                return','            end if']
    for arg,value in packed:
        if value['intent']=='out':
            section=','.join([':']*value['rank'])
            lines += [f'            {arg}=cmplx({arg}_pairs(1,{section}),{arg}_pairs(2,{section}),kind=cg_kind)']
    return lines+[f'        end subroutine {name}']
