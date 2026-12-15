# SPDX-License-Identifier: MIT
"""Synchronous solver callbacks borrowing two square real vector operators."""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk

SIGNATURE='two_operators_and_vector_to_vector'


def is_output(rule):
    return rule.get('signature')==SIGNATURE


def interface(module,name):
    bodies=[b for block in walk(module,F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for b in block.content if isinstance(b,F.Subroutine_Body)
            and str(b.content[0].items[1]).lower()==name]
    if len(bodies)!=1:raise ValueError('nested callbacks need one local abstract subroutine')
    body=bodies[0];prefix,_,args,binding=body.content[0].items
    prefixes=[str(p).lower() for p in prefix.items] if prefix is not None else []
    if prefixes not in ([],['recursive']) or args is None or binding is not None:
        raise ValueError('nested callbacks require ordinary non-pure subroutines')
    names=[str(a).lower() for a in args.items]
    if len(set(names))!=len(names):raise ValueError('nested callback arguments must be distinct')
    declared={};procedures={}
    for statement in walk(body,F.Type_Declaration_Stmt):
        dtype,attrs,entities=statement.items
        for entity in entities.items:
            declared[str(entity.items[0]).lower()]=(str(dtype).lower().replace(' ','').replace('kind=',''),
                {str(a).lower() for a in attrs.items} if attrs else set(),entity)
    for statement in walk(body,F.Procedure_Declaration_Stmt):
        provider,attrs,entities=statement.items
        if attrs is not None:raise ValueError('nested operator procedures cannot have attributes')
        for entity in entities.items:procedures[str(entity).lower()]=str(provider).lower()
    return names,declared,procedures


def check(declared,name,dtype,intent,rank):
    if name not in declared:raise ValueError('nested callback data needs explicit declarations')
    actual,attrs,entity=declared[name];shape=entity.items[1]
    if (actual!=dtype or attrs!={'intent('+intent+')'} or any(entity.items[2:])
            or (shape is not None if rank==0 else
                not isinstance(shape,F.Assumed_Shape_Spec_List) or len(shape.items)!=rank
                or any(str(s)!=':' for s in shape.items))):
        raise ValueError('nested callback declaration disagrees with the reviewed protocol')


def validate(rule,module,kind):
    if (type(rule['error_status']) is not int or not 0<rule['error_status']<2**31
            or not isinstance(rule.get('native_status_argument'),str)):
        raise ValueError('nested callbacks require separate native integer transport status')
    validate_signature(module,rule['interface'],kind,rule['native_status_argument'])


def validate_signature(module,name,kind,transport=None):
    names,data,procedures=interface(module,name)
    if (len(names)!=(8 if transport else 7) or set(procedures)!=set(names[:2])
            or transport and names[-1]!=transport):
        raise ValueError('nested callbacks require two operators, rhs, tolerance, budget, solution, logical and transport status')
    for provider in set(procedures.values()):
        operator,declared,children=interface(module,provider)
        if len(operator)!=3 or children:raise ValueError('borrowed operators need vector input/output and logical outcome')
        check(declared,operator[0],'real('+kind+')','in',1)
        check(declared,operator[1],'real('+kind+')','out',1)
        check(declared,operator[2],'logical','out',0)
    for name,dtype,intent,rank in zip(names[2:],
            ('real('+kind+')','real('+kind+')','integer','real('+kind+')','logical','integer'),
            ('in','in','in','out','out','out'),(1,0,0,1,0,0)):
        check(data,name,dtype,intent,rank)


def c_parameters(rule):
    operator='int (*)(int, const double *, int, double *, int *, void *)'
    return ', '.join([operator,'void *',operator,'void *','int','const double *',
                      'double','int','int','double *','int *','void *'])


def module_declarations():
    return '''    integer, parameter :: cg_nested_integer_kind_guard=1/merge(1,0,kind(0)==c_int)
    abstract interface
        subroutine cg_nested_operator(x,y,ok)
            import cg_kind
            implicit none
            real(cg_kind), intent(in) :: x(:) !! shape (n); n=size(x)>=0
            real(cg_kind), intent(out) :: y(:) !! shape (n); operator result
            logical, intent(out) :: ok !! native numerical outcome
        end subroutine cg_nested_operator
    end interface
    type :: cg_nested_operator_context
        procedure(cg_nested_operator), pointer, nopass :: apply
        integer(c_int), pointer :: failure
        integer :: extent
        integer(c_int) :: error_status
    end type cg_nested_operator_context'''.splitlines()


def module_procedures():
    return '''    recursive function cg_apply_nested_operator(n,x,m,y,ok,context) result(status) &
            bind(c,name="")
        integer(c_int), value, intent(in) :: n !! input length
        real(c_double), intent(in) :: x(*) !! borrowed input storage; non-NULL, including empty calls
        integer(c_int), value, intent(in) :: m !! output capacity, equal to input length
        real(c_double), intent(out) :: y(*) !! caller output storage; non-NULL
        integer(c_int), intent(out) :: ok !! caller numerical-outcome slot; non-NULL
        type(c_ptr), value, intent(in) :: context !! live call-scoped operator context
        integer(c_int) :: status
        type(cg_nested_operator_context), pointer :: state
        real(cg_kind), allocatable :: values(:),product(:)
        integer :: info
        logical :: success
        nullify(state)
        status=1_c_int
        if (.not.c_associated(context)) return
        call c_f_pointer(context,state)
        if (.not.associated(state%failure).or..not.associated(state%apply)) return
        status=state%error_status
        if (state%failure/=0_c_int) return
        if (n<0.or.m/=n.or.n/=state%extent) then
            state%failure=state%error_status
            return
        end if
        allocate(values(n),product(n),stat=info)
        if (info/=0) then
            state%failure=state%error_status
            return
        end if
        values=x(1:n)
        product=0
        success=.false.
        call state%apply(values,product,success)
        if (state%failure/=0_c_int) return
        if (.not.success) product=0
        y(1:m)=product
        ok=merge(1_c_int,0_c_int,success)
        status=0_c_int
    end function cg_apply_nested_operator'''.splitlines()


def declaration(signature,function,rule):
    return ['        abstract interface',
        '            function '+signature+'(op1,ctx1,op2,ctx2,n,rhs,tolerance,budget,m,solution,ok,context) &',
        '                    result(status) bind(c)',
        '                import c_funptr,c_ptr,c_int,c_double','                implicit none',
        '                type(c_funptr), value, intent(in) :: op1,op2 !! borrowed operators',
        '                type(c_ptr), value, intent(in) :: ctx1,ctx2 !! borrowed operator contexts',
        '                integer(c_int), value, intent(in) :: n,m !! vector extents',
        '                real(c_double), intent(in) :: rhs(*) !! borrowed right-hand side',
        '                real(c_double), value, intent(in) :: tolerance !! native requested tolerance',
        '                integer(c_int), value, intent(in) :: budget !! native iteration budget',
        '                real(c_double), intent(out) :: solution(*) !! output solution',
        '                integer(c_int), intent(out) :: ok !! zero false, one true',
        '                type(c_ptr), value, intent(in) :: context !! caller context',
        '                integer(c_int) :: status','            end function '+signature,
        '        end interface','        procedure('+signature+'), pointer :: '+function]


def nullable_declaration(signature,pointer,rule):
    return ['        abstract interface',
        '            subroutine '+signature+'(op1,op2,rhs,tolerance,budget,solution,ok,transport)',
        '                import cg_kind,cg_nested_operator','                implicit none',
        '                procedure(cg_nested_operator) :: op1,op2 !! borrowed native operators',
        '                real(cg_kind), intent(in) :: rhs(:) !! shape (n); n=size(rhs)>=0',
        '                real(cg_kind), intent(in) :: tolerance !! native tolerance',
        '                integer, intent(in) :: budget !! native iteration budget',
        '                real(cg_kind), intent(out) :: solution(:) !! shape (n); solution',
        '                logical, intent(out) :: ok !! native numerical outcome',
        '                integer, intent(out) :: transport !! zero transport success',
        '            end subroutine '+signature,'        end interface',
        '        procedure('+signature+'), pointer :: '+pointer]


def adapter(name,function,rule):
    error=str(rule['error_status'])
    return ['        recursive subroutine '+name+'(op1,op2,rhs,tolerance,budget,solution,ok,transport)',
        '            procedure(cg_nested_operator) :: op1,op2 !! call-scoped native operators',
        '            real(cg_kind), intent(in) :: rhs(:) !! shape (n); n=size(rhs)>=0',
        '            real(cg_kind), intent(in) :: tolerance !! native requested tolerance',
        '            integer, intent(in) :: budget !! native iteration budget',
        '            real(cg_kind), intent(out) :: solution(:) !! shape (n); solution',
        '            logical, intent(out) :: ok !! native numerical outcome',
        '            integer, intent(out) :: transport !! zero transport success',
        '            type(cg_nested_operator_context), target :: contexts(2)',
        '            integer(c_int), target :: shared_failure',
        '            integer(c_int) :: status,flag','            integer :: i',
        '            nullify(contexts(1)%apply,contexts(2)%apply)',
        '            nullify(contexts(1)%failure,contexts(2)%failure)',
        '            solution=0','            ok=.false.','            transport='+error,
        '            if (cg_callback_failure/=0_c_int) return',
        '            if (size(rhs,kind=c_size_t)>int(huge(0_c_int),c_size_t).or. &',
        '                    size(solution,kind=c_size_t)/=size(rhs,kind=c_size_t)) then',
        '                cg_callback_failure='+error+'_c_int','                return','            end if',
        '            shared_failure=0_c_int','            contexts(1)%apply=>op1',
        '            contexts(2)%apply=>op2','            do i=1,2',
        '                contexts(i)%failure=>shared_failure',
        '                contexts(i)%extent=size(rhs)','                contexts(i)%error_status='+error+'_c_int',
        '            end do','            flag=0_c_int',
        '            status='+function+'(c_funloc(cg_apply_nested_operator),c_loc(contexts(1)), &',
        '                c_funloc(cg_apply_nested_operator),c_loc(contexts(2)), &',
        '                size(rhs,kind=c_int),rhs,real(tolerance,c_double),int(budget,c_int), &',
        '                size(solution,kind=c_int),solution,flag,'+rule['context']+')',
        '            nullify(contexts(1)%apply,contexts(2)%apply)',
        '            nullify(contexts(1)%failure,contexts(2)%failure)',
        '            if (status/=0_c_int.or.shared_failure/=0_c_int.or.(flag/=0.and.flag/=1)) then',
        '                cg_callback_failure='+error+'_c_int','                solution=0','                return',
        '            end if','            ok=flag==1_c_int','            transport=0',
        '        end subroutine '+name]
