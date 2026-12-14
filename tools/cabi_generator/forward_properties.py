# SPDX-License-Identifier: MIT
"""Read reviewed public value components through an existing owning box."""
import re
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import forward_methods
import generate
import forward_integer_kinds
import fortran_lines


def prepare(entry,config,tree,root,types,comment,dtype,*,integer_imports=None):
    required={'name','type','component','argument','output','shape','sizes',
              'allow_unallocated','description','argument_docs'}
    if not isinstance(entry,dict) or set(entry)-{'choices','integer_kind'}!=required:
        raise ValueError('property requires a reviewed owner, public component and output contract')
    for key in ('name','type','component','argument','output'):generate.identifier(entry[key])
    label=entry['type']
    if label not in types:raise ValueError('property requires a configured owning type')
    policy=types[label]['policy'];path=(root/policy['source']).resolve()
    if path!=(root/config['source']).resolve():tree,_=audit_parser.parse(path.read_text(encoding='utf-8'))
    _,typ=forward_methods.type_node(tree,policy['module'],policy['type'])
    private=any(isinstance(n,F.Private_Components_Stmt) for n in walk(typ))
    found=[]
    for declaration in walk(typ,F.Data_Component_Def_Stmt):
        native_type,attributes,entities=declaration.items
        attrs=[str(a).lower().replace(' ','') for a in attributes.items] if attributes else []
        for entity in entities.items:
            if str(entity.items[0]).lower()!=entry['component']:continue
            shape=entity.items[1]
            if shape is None and attributes:
                dimension=[a for a in attributes.items if str(a).lower().startswith('dimension')]
                if dimension:shape=dimension[0].items[1]
            found.append((str(native_type).lower().replace(' ',''),attrs,entity,shape))
    if len(found)!=1:raise ValueError('property must name one declared component')
    native_type,attrs,entity,shape=found[0]
    if ('private' in attrs or private and 'public' not in attrs or entity.items[2] is not None
            or any(a not in ('allocatable','public','private') and not a.startswith('dimension(') for a in attrs)):
        raise ValueError('property component must be accessible value data')
    rank=len(shape.items) if shape else 0
    if not 0<=rank<=15:raise ValueError('property array rank must be in 0..15')
    if (not isinstance(entry['shape'],list) or len(entry['shape'])!=rank
            or not isinstance(entry['sizes'],list) or len(entry['sizes'])!=rank
            or type(entry['allow_unallocated']) is not bool
            or entry['allow_unallocated'] and ('allocatable' not in attrs or not rank)):
        raise ValueError('property shapes, size metadata and allocation policy must match the component')
    choices=entry.get('choices')
    if 'integer_kind' in entry and (choices is not None or not native_type.startswith('integer(')):
        raise ValueError('property integer_kind requires an explicit integer component kind')
    if native_type.startswith('character'):
        match=re.fullmatch(r'character\((?:len=)?(\d+)\)',native_type)
        if (not match or rank or 'allocatable' in attrs or not isinstance(choices,dict) or not choices
                or any(not isinstance(k,str) or not k or any(ord(c)<32 or ord(c)>126 for c in k)
                       or len(k)>int(match[1]) or k!=k.rstrip()
                       or type(v) is not int or not -(2**31)<=v<2**31 for k,v in choices.items())
                or len(set(choices.values()))!=len(choices)):
            raise ValueError('character property needs exact fixed-length scalar enum choices')
        result_type='integer'
    else:
        if choices is not None or not rank and 'allocatable' in attrs:
            raise ValueError('numeric properties cannot have choices or allocated scalars')
        result_type=(forward_integer_kinds.prepare_component(entry['integer_kind'],native_type,
                     tree,policy['module'],integer_imports) if 'integer_kind' in entry
                     else dtype(dict(type=native_type),config['kind_name']))
        if rank and not native_type.startswith(('real','complex','integer')):
            raise ValueError('array properties require numeric components')
    names=[entry['argument'],entry['output'],*entry['sizes'],config['status_argument']]
    if set(names)&{'allocated','shape','size','any','c_associated','c_f_pointer','trim'}:
        raise ValueError('property arguments shadow helper intrinsics; choose different names')
    for name in [*names,*entry['shape']]:generate.identifier(name)
    if 'integer_kind' in entry and entry['integer_kind']['kind'] in names:
        raise ValueError('property arguments must not shadow their integer kind')
    if (len(set(names))!=len(names) or entry['name'] in names
            or any(n.startswith('fb_') for n in names)
            or len(set(entry['shape']))!=rank or set(entry['shape']) & set(names)):
        raise ValueError('property names and dimension identifiers must be distinct')
    docs=entry['argument_docs']
    if not isinstance(docs,dict) or set(docs)!=set(names):
        raise ValueError('property argument_docs must describe every emitted argument')
    owner,value,status=entry['argument'],entry['output'],config['status_argument']
    dims=','.join(':' for _ in range(rank));suffix='('+dims+')' if rank else ''
    body=['    recursive subroutine '+entry['name']+'('+','.join(names)+')',
          '        !! '+comment(entry['description'])]
    for i,dim in enumerate(entry['shape'],1):
        body+=['        !! @dimension '+dim+' = size('+value+','+str(i)+')',
               '        !! @require '+dim+' >= 0']
    body+=['        type(c_ptr), intent(in) :: '+owner+' !! '+comment(docs[owner]),
           '        '+result_type+', intent(out) :: '+value+suffix+' !! '+
           ('shape ('+','.join(entry['shape'])+'); ' if rank else '')+comment(docs[value])]
    for size in entry['sizes']:
        body+=['        integer, intent(out) :: '+size+' !! '+comment(docs[size])]
    body+=['        integer, intent(out) :: '+status+' !! '+comment(docs[status]),
           '        type('+types[label]['box']+'), pointer :: fb_property_owner',
           '        '+status+'='+str(config['invalid_status']),
           '        '+value+('=.false.' if result_type=='logical' else '=0')]
    body+=['        '+size+'=0' for size in entry['sizes']]
    body+=['        if (.not.c_associated('+owner+')) return',
           '        call c_f_pointer('+owner+',fb_property_owner)',
           '        if (.not.allocated(fb_property_owner%value)) return']
    member='fb_property_owner%value%'+entry['component']
    if rank:
        if 'allocatable' in attrs:
            body+=['        if (.not.allocated('+member+')) then']
            if entry['allow_unallocated']:body+=['            '+status+'=0']
            body+=['            return','        end if']
        body+=['        '+size+'=size('+member+','+str(i)+')' for i,size in enumerate(entry['sizes'],1)]
        body+=['        if (any(shape('+value+')<['+','.join(entry['sizes'])+'])) return',
               '        '+value+'('+','.join('1:'+s for s in entry['sizes'])+')='+member]
    elif choices is not None:
        body+=['        select case (trim('+member+'))']
        for key,code in choices.items():
            literal='(-2147483647-1)' if code==-(2**31) else str(code)
            body+=["        case ('"+key.replace("'","''")+"')",'            '+value+'='+literal]
        body+=['        case default','            return','        end select']
    else:body+=['        '+value+'='+member]
    body+=['        '+status+'=0','    end subroutine '+entry['name']]
    return fortran_lines.fold(body),label
