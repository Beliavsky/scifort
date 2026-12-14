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
                or value['category'] not in ('real','complex','integer')
                or type(value['rank']) is not int or value['rank'] not in (1,2,3)
                or value['intent'] not in ('in','out')
                or value['category']=='integer' and value['intent']!='in'):
            raise ValueError('callback arrays require real/complex in/out or integer input, rank 1..3')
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
    native_status=rule.get('native_status_argument')
    extra=1 if 'native_status_argument' in rule else 0
    prefixes=[str(p).lower() for p in prefix.items] if prefix is not None else []
    if prefixes not in ([],['recursive']) or binding is not None or args is None or len(args.items)!=len(values)+extra:
        raise ValueError('array callback requires a non-pure subroutine matching the argument records')
    names=[str(arg).lower() for arg in args.items]
    if extra and (not isinstance(native_status,str) or native_status!=names[-1]):
        raise ValueError('native_status_argument must name the trailing native integer output')
    if len(set(names))!=len(names):raise ValueError('callback argument names must be distinct')
    declared={}
    for declaration in walk(bodies[0],F.Type_Declaration_Stmt):
        dtype,attrs,entities=declaration.items
        attributes={str(a).lower() for a in attrs.items} if attrs else set()
        for entity in entities.items:declared[str(entity.items[0]).lower()]=dtype,attributes,entity
    if extra:
        if native_status not in declared:
            raise ValueError('native callback status requires an explicit declaration')
        dtype,attrs,entity=declared[native_status]
        if str(dtype).lower()!='integer' or attrs!={'intent(out)'} or any(entity.items[1:]):
            raise ValueError('native callback status requires default integer scalar intent(out)')
    for name,value in zip(names,values):
        if name not in declared:raise ValueError('explicit callback argument declarations required')
        dtype,attrs,entity=declared[name];shape=entity.items[1]
        if (str(dtype).lower().replace(' ','').replace('kind=','')!=native_type(value['category'],kind)
                or attrs!={f"intent({value['intent']})"} or any(entity.items[2:])
                or not isinstance(shape,F.Assumed_Shape_Spec_List) or len(shape.items)!=value['rank']
                or any(str(s)!=':' for s in shape.items)):
            raise ValueError('callback declaration disagrees with reviewed array category/rank/intent')


def c_parameters(rule):
    params=[]
    for value in arguments(rule):
        base='int' if value['category']=='integer' else 'double'
        params += ['int']*value['rank']+[('const ' if value['intent']=='in' else '')+base+' *']
    return ', '.join(params+['void *'])


def tag(rule):
    return 'multi'+''.join(v['category'][0]+str(v['rank'])+v['intent'][-1] for v in arguments(rule))


def native_type(category,kind):return 'integer' if category=='integer' else category+'('+kind+')'


def declaration(signature,function,rule):
    args=[];declarations=[]
    for i,value in enumerate(arguments(rule)):
        name=f'a{i+1}';dims=[f'n{i+1}_{j+1}' for j in range(value['rank'])]
        args.append(','.join(dims+[name]))
        declarations += [f'                integer(c_int), value, intent(in) :: {d} !! logical extent, >=0'
                         for d in dims]
        transport='integer(c_int)' if value['category']=='integer' else 'real(c_double)'
        declarations += [f"                {transport}, intent({value['intent']}) :: {name}(*) "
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
    status='cg_native_status' if 'native_status_argument' in rule else None
    parameters=names+([status] if status else [])
    lines=[f"        recursive subroutine {name}({','.join(parameters)})"]
    for arg,value in zip(names,values):
        lines += [f"            {native_type(value['category'],'cg_kind')}, intent({value['intent']}) :: "
                  f"{arg}({','.join([':']*value['rank'])}) !! unrestricted array extents"]
    if status:lines += [f'            integer, intent(out) :: {status} !! native callback outcome; zero on success']
    lines += ['            integer(c_int) :: cg_status']
    packed=[(arg,value) for arg,value in zip(names,values) if value['category']=='complex']
    for arg,value in packed:
        lines += [f"            real(c_double), allocatable :: {arg}_pairs({','.join([':']*(value['rank']+1))})"]
    if packed:lines += ['            integer :: cg_allocation_status']
    if status:lines += [f"            {status}={rule['error_status']}"]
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
    if status:lines += [f'            {status}=0']
    return lines+[f'        end subroutine {name}']


def nullable_declaration(signature,pointer,rule):
    values=arguments(rule);names=['a'+str(i+1) for i in range(len(values))]
    status='cg_native_status' if 'native_status_argument' in rule else None
    parameters=names+([status] if status else [])
    lines=['        abstract interface',
           '            subroutine '+signature+'('+','.join(parameters)+')',
           '                import cg_kind','                implicit none']
    for name,value in zip(names,values):
        dimensions=','.join(':' for _ in range(value['rank']))
        lines+=['                '+native_type(value['category'],'cg_kind')+', intent('+value['intent']+') :: '+
                name+'('+dimensions+') !! unrestricted callback extents']
    if status:lines+=['                integer, intent(out) :: '+status+' !! native callback outcome']
    return lines+['            end subroutine','        end interface',
                  '        procedure('+signature+'), pointer :: '+pointer]
