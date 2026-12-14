# SPDX-License-Identifier: MIT
"""Reviewed native value objects behind caller-owned opaque box handles."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache
import forward_owned_components


def prepare(policies,config,root):
    if not isinstance(policies,dict) or not policies:
        raise ValueError('owned_types requires a nonempty named type policy')
    result={};factories=set();parsed={}
    for label,policy in policies.items():
        generate.identifier(label)
        fields={'source','module','type','create','destroy','copy_policy','allocation_status','component_types'}
        if not isinstance(policy,dict) or set(policy)!=fields or policy['copy_policy']!='allocatable_value':
            raise ValueError('owned type requires reviewed allocatable_value copying and factory policy')
        for key in ('module','type','create','destroy'):generate.identifier(policy[key])
        if (config['status_argument']=='handle'
                or any(policy[k] in ('handle',config['status_argument']) or policy[k].startswith('fb_')
                       for k in ('create','destroy'))):
            raise ValueError('owned factories must not collide with their arguments or reserved locals')
        allocation=policy['allocation_status']
        if type(allocation) is not int or not 0<allocation<2**31:
            raise ValueError('owned allocation status must be a positive C integer')
        if (policy['create']==policy['destroy'] or factories & {policy['create'],policy['destroy']}):
            raise ValueError('owned factories must have distinct names')
        factories.update((policy['create'],policy['destroy']))
        components=policy['component_types']
        if not isinstance(components,list):raise ValueError('component_types must list exact native type providers')
        descriptors=[{k:policy[k] for k in ('source','module','type')},*components]
        providers={};nodes={};imports={}
        for descriptor in descriptors:
            if not isinstance(descriptor,dict) or set(descriptor)!={'source','module','type'}:
                raise ValueError('component type requires source/module/type')
            for key in ('module','type'):generate.identifier(descriptor[key])
            if not isinstance(descriptor['source'],str) or not descriptor['source']:
                raise ValueError('owned source must name plain Fortran')
            identity=(descriptor['module'],descriptor['type'])
            if identity in providers:raise ValueError('owned component type providers must be distinct')
            source=(root/descriptor['source']).resolve();text=source.read_text(encoding='utf-8')
            if not generation_cache.cacheable_source(text):raise ValueError('owned types require tracked plain Fortran')
            # Several roots/components may share one provider. Reuse its AST
            # only within this review, keyed by exact path and current content.
            key=(source,text)
            if key not in parsed:
                try:parsed[key],_=audit_parser.parse(text)
                except (AssertionError,generate.FortranSyntaxError) as error:
                    raise ValueError('owned provider cannot be inspected as supported Fortran') from error
            tree=parsed[key]
            modules=[m for m in walk(tree,F.Module) if str(m.content[0].items[1]).lower()==identity[0]]
            if len(modules)!=1:raise ValueError('owned provider must define its reviewed module')
            module=modules[0]
            types=[t for t in walk(module,F.Derived_Type_Def) if str(t.content[0].items[1]).lower()==identity[1]]
            if len(types)!=1:raise ValueError('owned provider must define its reviewed type')
            providers[identity]=(source,tree);nodes[identity]=types[0];imports[identity]=discover.imports(module)
        identity=(policy['module'],policy['type'])
        source,tree=providers[identity]
        if policy['type'] not in generate.public_api(source,policy['module'],tree=tree):
            raise ValueError('owning root type must be public')
        seen=set()
        def review(key):
            if key in seen:return
            if key not in nodes:raise ValueError('nested owned component needs an exact reviewed provider')
            seen.add(key);node=nodes[key]
            attrs,_,params=node.content[0].items
            if params is not None or any(str(a).lower() not in ('public','private') for a in (attrs.items if attrs else ())):
                raise ValueError('owned inheritance and type parameters are unsupported')
            for item in walk(node):
                if type(item).__name__ in ('Proc_Component_Def_Stmt','Procedure_Declaration_Stmt','Final_Binding'):
                    raise ValueError('owned value copying rejects procedure components and finalizers')
                if type(item).__name__=='Generic_Binding' and re.search(r'assignment\s*\(',str(item).lower()):
                    raise ValueError('owned value copying rejects type-bound defined assignment')
            for declaration in walk(node,F.Data_Component_Def_Stmt):
                typ,attributes,_=declaration.items
                attributes=[str(a).lower() for a in attributes.items] if attributes else []
                if any(a not in ('allocatable','public','private') and not a.startswith('dimension(') for a in attributes):
                    raise ValueError('owned copying rejects pointers, coarrays and unsupported component attributes')
                text=str(typ).lower().replace(' ','')
                match=re.fullmatch(r'type\(([a-z][a-z0-9_]*)\)',text)
                if match:review(imports[key].get(match[1],(key[0],match[1])))
                elif not re.match(r'^(real|complex|integer|logical|character)(\(|$)',text):
                    raise ValueError('owned component type is not a reviewed value')
        review(identity)
        if seen!=set(providers):raise ValueError('component_types contains unreferenced providers')
        alias='fb_owned_type_'+label;box='fb_owned_box_'+label
        generate.identifier(alias);generate.identifier(box)
        result[label]=dict(policy=policy,alias=alias,box=box)
    return result


def bind(mapping,args,node,tree,config,types,*,root=None):
    model=dict(declarations=[],prepare=[],commit=[],actuals={},used=set(),mutable=False,
               output_completions={})
    if not isinstance(mapping,dict):
        raise ValueError('owned_arguments must map native scalar objects')
    if not mapping:return model
    native={a['name']:a for a in args}
    if set(mapping)-set(native):raise ValueError('owned arguments must name native dummies')
    module=next(m for m in walk(tree,F.Module) if str(m.content[0].items[1]).lower()==config['native_module'])
    imports=dict(discover.imports(module),**discover.imports(node));handles=[]
    status=config['status_argument']
    for name,rule in mapping.items():
        if (not isinstance(rule,dict) or set(rule)-{'promote_optional','completion','component'}!={'type','access'}
                or not isinstance(rule['type'],str) or rule['type'] not in types):
            raise ValueError('owned argument requires a known type and access policy')
        access=rule['access']
        if access not in ('read','snapshot','transactional','output'):
            raise ValueError('owned access must be read, snapshot, transactional or output')
        if (('completion' in rule) != (access=='output')
                or access=='output' and 'promote_optional' in rule):
            raise ValueError('owned outputs require completion and cannot promote optional objects')
        info=native[name];attrs=set(info['attributes'])
        expected=('intent(out)' if access=='output' else
                  'intent(in)' if access in ('read','snapshot') else 'intent(inout)')
        promoted=rule.get('promote_optional',False)
        if ('promote_optional' in rule and (promoted is not True or not info['optional'])):
            raise ValueError('promote_optional must explicitly require an optional native object')
        match=re.fullmatch(r'(?:type|class)\(([a-z][a-z0-9_]*)\)',(info['type'] or '').replace(' ',''))
        entry=types[rule['type']];policy=entry['policy']
        component=None
        if 'component' in rule:
            if info['optional']!=promoted:
                raise ValueError('optional owned components require explicit promotion')
            component=forward_owned_components.review(rule['component'],info,access,node,tree,config,entry,root)
        else:
            # TARGET permits invocation-local pointer association in the native
            # callee; it does not change the scalar value/ownership contract.
            # No associated pointer may escape into an exported owned value.
            expected_attrs={expected}|({'optional'} if promoted else set())
            if 'target' in attrs:
                expected_attrs.add('target')
            if (not match or info['rank']!=0 or info['optional']!=promoted
                    or attrs!=expected_attrs):
                raise ValueError('owned arguments require a required scalar of the reviewed native intent')
            if imports.get(match[1],(config['native_module'],match[1]))!=(policy['module'],policy['type']):
                raise ValueError('owned argument identity disagrees with its native provider')
        pointer='fb_object_'+name;work='fb_work_'+name
        generate.identifier(pointer);generate.identifier(work)
        model['used'].add(rule['type']);handles.append(name)
        model['declarations']+=['        type('+entry['box']+'), pointer :: '+pointer]
        model['prepare']+=['        '+status+'='+str(config['invalid_status']),
            '        if (.not.c_associated('+name+')) return','        call c_f_pointer('+name+','+pointer+')',
            '        if (.not.allocated('+pointer+'%value)) return']
        actual=pointer+'%value'
        if access in ('snapshot','transactional','output'):
            model['mutable']=access in ('transactional','output') or model['mutable']
            model['declarations']+=['        type('+entry['alias']+'), allocatable :: '+work,
                                     '        integer :: fb_allocation_'+name]
            model['prepare']+=['        '+status+'='+str(policy['allocation_status']),
                '        allocate('+work+('' if access=='output' else ',source='+pointer+'%value')+
                    ',stat=fb_allocation_'+name+')',
                '        if (fb_allocation_'+name+'/=0) return']
            actual=work
            if access in ('transactional','output'):
                model['commit']+=['        call move_alloc('+work+','+pointer+'%value)']
            if access=='output':
                model['output_completions'][name]=dict(type=rule['type'],completion=rule['completion'])
        model['actuals'][name]=actual+('%'+component if component else '')
        info.update(type='type(c_ptr)',rank=0,shape=None,intent='in',attributes=['intent(in)'],optional=False,_owned=True)
    if len(handles)>1:
        checks=['        '+status+'='+str(config['invalid_status'])]
        for i,a in enumerate(handles):
            for b in handles[i+1:]:checks+=['        if (c_associated('+a+','+b+')) return']
        model['prepare']=checks+model['prepare']
    return model


def definitions(types,status):
    lines=[];bodies=[];names=[]
    for entry in types.values():
        policy=entry['policy'];box=entry['box'];alias=entry['alias']
        lines+=['    type :: '+box,'        type('+alias+'), allocatable :: value','    end type '+box]
        create=policy['create'];destroy=policy['destroy'];allocation=str(policy['allocation_status'])
        names.extend((create,destroy))
        bodies+=['    recursive subroutine '+create+'(handle,'+status+')',
            '        !! Allocate one independently owned native value object.',
            '        type(c_ptr), intent(out) :: handle !! owning handle; null on allocation failure',
            '        integer, intent(out) :: '+status+' !! zero success; configured allocation error otherwise',
            '        type('+box+'), pointer :: object','        integer :: info',
            '        handle=c_null_ptr','        '+status+'='+allocation,'        allocate(object,stat=info)',
            '        if (info/=0) return','        allocate(object%value,stat=info)',
            '        if (info/=0) then','            deallocate(object)','            return','        end if',
            '        handle=c_loc(object)','        '+status+'=0','    end subroutine '+create,
            '    recursive subroutine '+destroy+'(handle,'+status+')',
            '        !! Release an owned box; repeated destruction of a null slot succeeds.',
            '        type(c_ptr), intent(inout) :: handle !! owning slot; all aliases become invalid',
            '        integer, intent(out) :: '+status+' !! zero on success, including a null slot',
            '        type('+box+'), pointer :: object','        if (c_associated(handle)) then',
            '            call c_f_pointer(handle,object)','            deallocate(object)',
            '            handle=c_null_ptr','        end if','        '+status+'=0','    end subroutine '+destroy]
    return lines,bodies,names
