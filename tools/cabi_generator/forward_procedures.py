# SPDX-License-Identifier: MIT
"""Forward reviewed synchronous callbacks with explicit native interfaces.

Only interface declarations are inspected; native numerical bodies stay native.
"""
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_array_functions
import forward_allocated_callbacks
import forward_predicates
import forward_array_subroutines
import forward_logical_status_callbacks
import forward_nested_operator_callbacks
import forward_numeric_predicates
import forward_vector_reductions
import forward_packed_callbacks
import forward_callback_capture
import forward_borrowed_vectors
import forward_scalar_functions
import forward_record_callbacks


def describe(node,args):
    spec=next(n for n in node.content if isinstance(n,F.Specification_Part))
    records={a['name']:a for a in args}
    for decl in (d for d in spec.content if isinstance(d,F.Procedure_Declaration_Stmt)):
        interface,attributes,entities=decl.items
        if not any(str(e).lower() in records for e in entities.items):continue
        attrs=[str(a).lower().replace(' ','') for a in attributes.items] if attributes else []
        for entity in entities.items:
            name=str(entity).lower()
            if name not in records:continue
            records[name].update(type='procedure('+str(interface).lower()+')',rank=0,shape=None,
                optional='optional' in attrs,attributes=attrs,_procedure=True)
    return args


def prepare(rules,args,node,tree,config,root):
    if not isinstance(rules,dict) or set(rules)-{a['name'] for a in args}:
        raise ValueError('callback_adapters must select known native procedure inputs')
    native_module=next(m for m in walk(tree,F.Module)
                       if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(native_module),**discover.imports(node))
    interfaces={};adapters=[];actuals={};declarations=[];initialize=[];has_inplace=False
    type_imports={}
    for arg in args:
        name=arg['name']
        if name not in rules:continue
        rule=rules[name]
        if isinstance(rule,dict) and rule.get('mode') in ('record_stop_subroutine','scalar_function','array_function','allocated_array_function','pure_predicate','numeric_predicate','array_subroutine','array_logical_status_subroutine','nested_operator_solver_subroutine','vector_reduction','packed_array_subroutine','borrowed_vector_function'):
            helper={'array_function':forward_array_functions,
                    'allocated_array_function':forward_allocated_callbacks,
                    'pure_predicate':forward_predicates,'array_subroutine':forward_array_subroutines,
                    'array_logical_status_subroutine':forward_logical_status_callbacks,
                    'nested_operator_solver_subroutine':forward_nested_operator_callbacks,
                    'numeric_predicate':forward_numeric_predicates,
                    'vector_reduction':forward_vector_reductions,
                    'packed_array_subroutine':forward_packed_callbacks,
                    'borrowed_vector_function':forward_borrowed_vectors,
                    'scalar_function':forward_scalar_functions,
                    'record_stop_subroutine':forward_record_callbacks}[rule['mode']]
            function=helper.prepare(rule,arg,tree,imports,config,root)
            for key,value in function['interfaces'].items():
                if key in interfaces and interfaces[key]!=value:raise ValueError('callback interfaces collide')
                interfaces[key]=value
            adapters+=function['adapters'];declarations+=function['declarations']
            initialize+=function['initialize'];actuals[name]=function['actual']
            for alias,provider in function.get('type_imports',{}).items():
                if alias in type_imports and type_imports[alias]!=provider:
                    raise ValueError('callback record type imports collide')
                type_imports[alias]=provider
            continue
        has_inplace=True
        if (not isinstance(rule,dict) or set(rule)!={'source','module','interface','category','rank','lifetime'}
                or rule['category'] not in ('real','complex') or type(rule['rank']) is not int
                or not 1<=rule['rank']<=3 or rule['lifetime']!='call' or not arg.get('_procedure')):
            raise ValueError('callbacks require a reviewed real/complex rank 1..3 in-place procedure')
        if set(arg['attributes'])-{'optional','intent(in)'}:
            raise ValueError('adapted callbacks cannot carry procedure-pointer ownership')
        if not isinstance(rule['source'],str) or not rule['source']:
            raise ValueError('callback source must name a plain Fortran source')
        for key in ('module','interface'):generate.identifier(rule[key])
        local=arg['type'][len('procedure('):-1]
        actual=imports.get(local,(config['native_module'],local))
        if actual!=(rule['module'],rule['interface']):
            raise ValueError('callback adapter disagrees with native interface/import')
        source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
        if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
        if source==(root/config['source']).resolve():parsed=tree
        else:parsed,_=audit_parser.parse(text)
        modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
        if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
        bodies=[body for block in walk(modules[0],F.Interface_Block)
                if str(block.content[0]).lower()=='abstract interface'
                for body in block.content if isinstance(body,F.Subroutine_Body)
                and str(body.content[0].items[1]).lower()==rule['interface']]
        if len(bodies)!=1:raise ValueError('callback needs one local abstract subroutine interface')
        prefix,_,parameters,binding=bodies[0].content[0].items
        if prefix is not None or binding is not None or parameters is None or len(parameters.items)!=1:
            raise ValueError('in-place callbacks require a non-pure one-array subroutine')
        declared=[]
        for decl in walk(bodies[0],F.Type_Declaration_Stmt):
            typ,attrs,entities=decl.items
            for entity in entities.items:
                if str(entity.items[0]).lower()==str(parameters.items[0]).lower():declared.append((typ,attrs,entity))
        if len(declared)!=1:raise ValueError('callback array requires an explicit declaration')
        typ,attrs,entity=declared[0];shape=entity.items[1]
        rank=rule['rank'];category=rule['category'];kind=config['kind_name']
        if (str(typ).lower().replace(' ','').replace('kind=','')!=category+'('+kind+')'
                or attrs is None or {str(a).lower() for a in attrs.items}!={'intent(inout)'}
                or any(entity.items[2:]) or not isinstance(shape,F.Assumed_Shape_Spec_List)
                or len(shape.items)!=rank or any(str(s)!=':' for s in shape.items)):
            raise ValueError('callback declarations disagree with reviewed category, rank or in-place intent')
        paired='fb_pair_'+category+'_'+str(rank);adapter='fb_adapter_'+name
        generate.identifier(adapter)
        dimensions=','.join(':' for _ in range(rank))
        symbols=','.join('n'+str(i+1) for i in range(rank))
        note='; '.join('n'+str(i+1)+'=size(values,'+str(i+1)+')>=0' for i in range(rank))
        interfaces[paired]=[
            '    abstract interface','        subroutine '+paired+'(values,result)',
            '            !! '+note,
            '            import '+kind,'            implicit none',
            '            '+category+'('+kind+'), intent(in) :: values('+dimensions+') !! shape ('+symbols+'); input',
            '            '+category+'('+kind+'), intent(out) :: result('+dimensions+') !! shape ('+symbols+'); output',
            '        end subroutine '+paired,'    end interface']
        optional=arg['optional']
        arg.update(type='procedure('+paired+')',attributes=['intent(in)']+(['optional'] if optional else []),
                   _paired_procedure=paired)
        inplace=None
        if optional:
            inplace='fb_inplace_'+category+'_'+str(rank)
            interfaces[inplace]=[
                '    abstract interface','        subroutine '+inplace+'(values)',
                '            !! '+note,
                '            import '+kind,'            implicit none',
                '            '+category+'('+kind+'), intent(inout) :: values('+dimensions+') !! shape ('+symbols+'); values',
                '        end subroutine '+inplace,'    end interface']
        callback,actual,local_declarations,local_initialize=forward_callback_capture.prepare(
            name,paired,inplace,adapter,optional)
        actuals[name]=actual
        declarations+=local_declarations
        initialize+=local_initialize
        adapters += ['        recursive subroutine '+adapter+'(fb_values)',
            '            !! '+note.replace('size(values,','size(fb_values,'),
            '            '+category+'('+kind+'), intent(inout) :: fb_values('+dimensions+') !! shape ('+symbols+'); values',
            '            '+category+'('+kind+'), allocatable :: fb_output('+dimensions+')',
            '            integer :: fb_allocation_status',
            '            if (fb_callback_failure/=0) return',
            '            allocate(fb_output,mold=fb_values,stat=fb_allocation_status)',
            '            if (fb_allocation_status/=0) then',
            '                fb_callback_failure='+str(config['invalid_status']),
            '                return','            end if',
            '            call '+callback+'(fb_values,fb_output)',
            '            fb_values=fb_output','        end subroutine '+adapter]
    if adapters:
        declarations=['        integer :: fb_callback_failure',*declarations]
        initialize=['        fb_callback_failure=0',*initialize]
    return dict(interfaces=interfaces,adapters=adapters,actuals=actuals,
                declarations=declarations,initialize=initialize,has_inplace=has_inplace,
                type_imports=type_imports)


def declaration(arg,doc):
    return '        '+arg['type']+(', optional' if arg['optional'] else '')+' :: '+arg['name']+' !! '+doc
