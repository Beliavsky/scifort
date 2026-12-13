# SPDX-License-Identifier: MIT
"""Pack reviewed runtime-rank callback arrays and scalar metadata into vectors."""
import hashlib
import json
from fparser.two import Fortran2003 as F
from fparser.two.utils import walk
import audit_parser
import discover
import generate
import generation_cache


def layout(records):
    if not isinstance(records,list) or not 2<=len(records)<=6:
        raise ValueError('packed callbacks require 2..6 reviewed data arguments')
    transport=[];arrays=[]
    for i,record in enumerate(records):
        if not isinstance(record,dict):raise ValueError('packed callback argument rules must be objects')
        character=record.get('category')=='character'
        if (set(record)!=({'category','rank','intent','choices'} if character else {'category','rank','intent'})
                or record['category'] not in ('real','complex','integer','character')
                or record['intent'] not in ('in','out')
                or not (record['rank']=='runtime' or type(record['rank']) is int and record['rank']==0)):
            raise ValueError('packed callbacks require reviewed numeric runtime arrays or input scalars')
        if record['rank']=='runtime':
            if character or record['intent']=='out' and record['category']=='integer':
                raise ValueError('runtime callback arrays require numeric inputs or real/complex outputs')
            arrays.append(i)
            transport.append(dict(category='integer',rank=1,intent='in'))
        elif record['intent']!='in':raise ValueError('packed scalar arguments must be inputs')
        if character:
            choices=record['choices']
            if (not isinstance(choices,dict) or not choices
                    or any(not isinstance(s,str) or not s or s!=s.rstrip()
                        or any(not 32<=ord(c)<=126 for c in s)
                        or type(code) is not int or not -2**31<=code<2**31 for s,code in choices.items())
                    or len(set(choices.values()))!=len(choices)):
                raise ValueError('packed character scalars require printable strings and distinct C integer codes')
        transport.append(dict(category='integer' if character else record['category'],rank=1,intent=record['intent']))
    if (len(arrays)!=2 or sorted(records[i]['intent'] for i in arrays)!=['in','out']
            or len(transport)>8):
        raise ValueError('packed callbacks require one runtime input and one runtime output, at most eight vector records')
    return transport


def interface_name(records):
    layout(records)
    return 'fb_packed_'+hashlib.sha256(json.dumps(records,sort_keys=True).encode('ascii')).hexdigest()[:24]


def prepare(rule,arg,tree,imports,config,root):
    fields={'source','module','interface','mode','arguments','status_argument','minimum_rank','maximum_rank','lifetime'}
    if (not isinstance(rule,dict) or set(rule)!=fields or rule['mode']!='packed_array_subroutine'
            or rule['lifetime']!='call' or not arg.get('_procedure') or arg['optional']
            or set(arg['attributes'])-{'intent(in)'}
            or any(type(rule[k]) is not int for k in ('minimum_rank','maximum_rank'))
            or not 0<=rule['minimum_rank']<=rule['maximum_rank']<=15):
        raise ValueError('packed callbacks require a required synchronous subroutine and reviewed rank interval')
    if not isinstance(rule['source'],str) or not rule['source']:raise ValueError('callback source must name plain Fortran')
    for k in ('module','interface','status_argument'):generate.identifier(rule[k])
    local=arg['type'][len('procedure('):-1]
    if imports.get(local,(config['native_module'],local))!=(rule['module'],rule['interface']):
        raise ValueError('packed callback disagrees with the native interface import')
    records=rule['arguments'];transport=layout(records)
    source=(root/rule['source']).resolve();text=source.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):raise ValueError('callback source needs plain Fortran')
    parsed=tree if source==(root/config['source']).resolve() else audit_parser.parse(text)[0]
    modules=[m for m in walk(parsed,F.Module) if str(m.content[0].items[1]).lower()==rule['module']]
    if len(modules)!=1:raise ValueError('callback provider must contain its reviewed module')
    bodies=[b for block in walk(modules[0],F.Interface_Block)
            if str(block.content[0]).lower()=='abstract interface'
            for b in block.content if isinstance(b,F.Subroutine_Body)
            and str(b.content[0].items[1]).lower()==rule['interface']]
    if len(bodies)!=1:raise ValueError('packed callback requires one local abstract subroutine')
    body=bodies[0];prefix,_,parameters,binding=body.content[0].items
    if prefix is not None or binding is not None or parameters is None:
        raise ValueError('packed callback interface must be a non-pure native subroutine')
    args=audit_parser.arguments(body,discover.arguments);kind=config['kind_name']
    if len(args)!=len(records)+1 or args[-1]['name']!=rule['status_argument']:
        raise ValueError('packed callback data order and trailing native status must match its reviewed interface')
    status=args[-1]
    if status['type']!='integer' or status['rank']!=0 or status['attributes']!=['intent(out)']:
        raise ValueError('packed callback status must be an ordinary default-integer intent(out) scalar')
    for native,record in zip(args,records):
        dtype=native['type'].replace(' ','').replace('kind=','') if native['type'] else None
        expected=record['category'] if record['category']=='integer' else (
            'character(len=*)' if record['category']=='character' else record['category']+'('+kind+')')
        if expected=='character(len=*)' and dtype=='character(*)':dtype=expected
        if (dtype!=expected or native['optional'] or native['attributes']!=['intent('+record['intent']+')']
                or (not native.get('assumed_rank') if record['rank']=='runtime' else
                    native['rank']!=0 or native.get('assumed_rank'))):
            raise ValueError('packed callback declaration disagrees with its reviewed category/rank/intent')
    for decl in walk(body,F.Type_Declaration_Stmt):
        for entity in decl.items[2].items:
            if any(entity.items[2:]):raise ValueError('packed callback declarations cannot have initializers or entity lengths')
    paired=interface_name(records)
    declarations=['    abstract interface','        subroutine '+paired+'('+','.join('a'+str(i+1) for i in range(len(transport)))+',status)',
        '            import '+kind,'            implicit none']
    position=0
    for record in records:
        if record['rank']=='runtime':
            shape='a'+str(position+1);flat='a'+str(position+2)
            declarations+=['            !! r_'+shape+'=size('+shape+'), 0<=r_'+shape+'<=15; extents >=0.',
                '            !! n_'+flat+'=product('+shape+'); product of an empty shape is 1.',
                '            integer, intent(in) :: '+shape+'(:) !! shape (r_'+shape+'); native array extents']
            dtype=record['category']+('('+kind+')' if record['category']!='integer' else '')
            declarations+=['            '+dtype+', intent('+record['intent']+') :: '+flat+
                '(:) !! shape (n_'+flat+'); native array elements in Fortran order']
            position+=2
        else:
            name='a'+str(position+1);category='integer' if record['category']=='character' else record['category']
            dtype=category+('('+kind+')' if category!='integer' else '')
            declarations+=['            '+dtype+', intent(in) :: '+name+'(:) !! shape (1); encoded native input scalar']
            position+=1
    declarations+=['            integer, intent(out) :: status !! zero success; callback failure otherwise',
                  '        end subroutine '+paired,'    end interface']
    adapter='fb_adapter_'+arg['name'];generate.identifier(adapter)
    arg.update(type='procedure('+paired+')',attributes=['intent(in)'],_paired_procedure=paired)
    return dict(interfaces={paired:declarations},adapters=adapter_lines(adapter,arg['name'],records,rule,kind,config['invalid_status']),
                declarations=[],initialize=[],actual=adapter)


def adapter_lines(adapter,callback,records,rule,kind,failure):
    names=['fb_a'+str(i+1) for i in range(len(records))]
    lines=['        recursive subroutine '+adapter+'('+','.join(names)+',fb_status)']
    for name,record in zip(names,records):
        dtype=record['category']+('('+kind+')' if record['category'] not in ('integer','character') else '')
        if record['category']=='character':dtype='character(len=*)'
        if record['rank']=='runtime':
            lines+=['            !! r_'+name+'=rank('+name+'); d_'+name+'(i)=size('+name+',i)>=0.',
                '            !! Reviewed ranks '+str(rule['minimum_rank'])+'..'+str(rule['maximum_rank'])+'; empty extents permitted.']
        lines+=['            '+dtype+', intent('+record['intent']+') :: '+name+
                ('(..) !! shape (d_'+name+'(1),...,d_'+name+'(r_'+name+')); native callback array'
                 if record['rank']=='runtime' else ' !! native input scalar; packed into one vector element')]
    lines+=['            integer, intent(out) :: fb_status !! zero success; transport/callback failure otherwise',
            '            integer :: fb_allocation_status']
    for name,record in zip(names,records):
        if record['rank']=='runtime':
            dtype=record['category']+('('+kind+')' if record['category']!='integer' else '')
            lines+=['            '+dtype+', allocatable :: '+name+'_flat(:)']
        if record['category']=='character':lines+=['            integer :: '+name+'_code']
    lines+=['            fb_status='+str(failure),'            if (fb_callback_failure/=0) then',
        '                fb_status=fb_callback_failure','                return','            end if']
    checks=[]
    for name,record in zip(names,records):
        if record['rank']=='runtime':
            checks+=['            if (rank('+name+')<'+str(rule['minimum_rank'])+'.or.rank('+name+')>'+str(rule['maximum_rank'])+') then',
                '                fb_callback_failure='+str(failure),'                return','            end if',
                '            if (size('+name+',kind=selected_int_kind(18))>huge(0)) then',
                '                fb_callback_failure='+str(failure),'                return','            end if']
        if record['category']=='character':
            checks+=['            select case (trim('+name+'))']
            for text,code in record['choices'].items():
                literal='(-2147483647-1)' if code==-2**31 else str(code)
                checks += ["            case ('"+text.replace("'","''")+"')",'                '+name+'_code='+literal]
            checks+=['            case default','                fb_callback_failure='+str(failure),
                     '                return','            end select']
    lines+=checks
    actuals=[]
    for name,record in zip(names,records):
        if record['rank']=='runtime':
            lines+=['            allocate('+name+'_flat(size('+name+')),stat=fb_allocation_status)',
                '            if (fb_allocation_status/=0) then','                fb_callback_failure='+str(failure),
                '                return','            end if']
            if record['intent']=='in':
                lines+=['            select rank ('+name+')']
                for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
                    lines+=['            rank ('+str(rank)+')','                '+name+'_flat(:)='+
                        ('['+name+']' if rank==0 else 'reshape('+name+',[size('+name+')])')]
                lines+=['            end select']
            actuals+=['shape('+name+')',name+'_flat']
        else:actuals+=['['+name+('_code' if record['category']=='character' else '')+']']
    lines+=['            call '+callback+'( &']
    lines+=['                '+a+', &' for a in actuals]
    lines+=['                fb_status)','            if (fb_status/=0) then',
            '                fb_callback_failure=fb_status','                return','            end if']
    for name,record in zip(names,records):
        if record['intent']!='out':continue
        lines+=['            select rank ('+name+')']
        for rank in range(rule['minimum_rank'],rule['maximum_rank']+1):
            lines+=['            rank ('+str(rank)+')','                '+name+'='+
                (name+'_flat(1)' if rank==0 else 'reshape('+name+'_flat,shape('+name+'))')]
        lines+=['            end select']
    return lines+['        end subroutine '+adapter]
