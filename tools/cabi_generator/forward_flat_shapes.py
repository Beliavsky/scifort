# SPDX-License-Identifier: MIT
"""Validate reviewed native grid metadata against a required input extent."""
import generate


def validate_limit(rule):
    if 'maximum_nonzero_product' in rule:
        value=rule['maximum_nonzero_product']
        if type(value) is not int or not 1<=value<2**31:
            raise ValueError('maximum_nonzero_product must be a positive default-integer limit')


def prepare(entry,args):
    rules=entry.get('flat_shape_inputs',{})
    if 'flat_shape_inputs' not in entry:return {}
    if not isinstance(rules,dict) or not rules:
        raise ValueError('flat_shape_inputs must review named required arrays')
    native={a['name']:a for a in args}
    for name,rule in rules.items():
        generate.identifier(name)
        if (not isinstance(rule,dict) or set(rule)-{'maximum_nonzero_product'}
                !={'shape','axis','minimum_rank','maximum_rank'}):
            raise ValueError('flat shape rules require shape/axis/minimum_rank/maximum_rank')
        for key in ('axis','minimum_rank','maximum_rank'):
            if type(rule[key]) is not int:raise ValueError('flat shape axes and ranks must be integers')
        shape=generate.identifier(rule['shape'])
        data=native.get(name);metadata=native.get(shape)
        if (data is None or data['optional'] or data.get('assumed_rank')
                or not 1<=rule['axis']<=data['rank']<=15
                or 'intent(in)' not in data['attributes']
                or set(data['attributes'])-{'intent(in)','contiguous','target'}
                or not data['type'].startswith(('real','complex','integer'))
                or metadata is None or metadata['optional'] or metadata.get('assumed_rank')
                or metadata['type']!='integer' or metadata['rank']!=1
                or metadata['attributes']!=['intent(in)'] or metadata['shape']!=':'
                or name==shape or not 0<=rule['minimum_rank']<=rule['maximum_rank']<2**31):
            raise ValueError('flat shape rules require numeric inputs and a required integer shape vector')
        validate_limit(rule)
    return rules


def limit_check(rule,shape,indent):
    if 'maximum_nonzero_product' not in rule:return []
    return [indent+'if (.not.fb_nonzero_product_fits('+shape+','+
            str(rule['maximum_nonzero_product'])+')) return']


def checks(rules):
    lines=[]
    for name,rule in rules.items():
        shape=rule['shape']
        lines+=['        if (size('+shape+')<'+str(rule['minimum_rank'])+
                '.or.size('+shape+')>'+str(rule['maximum_rank'])+') return',
            '        if (.not.fb_valid_shape('+shape+',size('+name+','+str(rule['axis'])+'),'+
                'storage_size('+name+')/8)) return',*limit_check(rule,shape,'        ')]
    return lines


def helper():
    return '''    recursive pure logical function fb_nonzero_product_fits(values,limit) result(ok)
        !! Check the product of max(1,extent), including for grids with empty axes.
        !! r=size(values)>=0; limit>=1; division guards every multiplication.
        integer, intent(in) :: values(:) !! shape (r); nonnegative grid extents
        integer, intent(in) :: limit !! largest reviewed nonzero-extent product
        integer :: count,extent,i
        ok=.false.
        if (limit<1.or.any(values<0)) return
        count=1
        do i=1,size(values)
            extent=max(1,values(i))
            if (extent>limit/count) return
            count=count*extent
        end do
        ok=.true.
    end function fb_nonzero_product_fits'''.splitlines()
