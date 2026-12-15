# SPDX-License-Identifier: MIT
"""Strict C/C++ typed/indexed clients retain exact IDs and callback error buffers."""
import json
import re
import shutil
import unittest
import test_elementwise_tokens_c_api as base
import test_quadrature_c_api as fixture


class TokenClientsTests(base.ElementwiseTokensTests):
    test_eight_methods_match_every_native_field_and_callback_count=None
    test_exact_large_integers_strings_shapes_and_empty_grids=None
    test_closure_exceptions_stopping_and_concurrency=None

    def test_strict_clients_for_eight_methods(self):
        for which,name in enumerate(base.METHODS):
            mode='typed' if which<4 else 'indexed'
            method=which%4
            stem='elementwise_'+mode+('_roots' if method%2==0 else '_minimize')
            policy=json.loads((fixture.ROOT/('bindings/cabi_config/'+stem+'.json')).read_text())
            abi=policy['subroutines'][name]
            header=fixture.ROOT/('include/scifort_generated_'+stem+'.h')
            params=re.search(r'void '+abi['symbol']+r'\(([^;]+)\);',header.read_text())[1]
            fields=[field for field,shape in abi['shapes'].items() if shape[0].startswith('capacity_')]
            integers={'nit','nfev','native_status','success'}
            reals=[field for field in fields if field not in integers]
            mapping={dim['name']:'6' for dim in abi['dimensions']}
            mapping.update(n='n',ndim='2',endpoints=str(2 if method==0 else 3),narguments='2',
                bracket='bracket',xl0='initial',xm0='initial',batch_shape='grid',arguments='items',
                callback='NULL',callback_context='NULL',has_maxiter='0',maxiter='0',
                status='&status',used='&used')
            mapping['f_'+mode]='objective'
            mapping['f_'+mode+'_context']='&failed'
            mapping.update({field:field for field in fields})
            for arg in abi['optional_arrays']:
                mapping.update({arg:'dummy','has_'+arg:'0','shape_'+arg:'grid',
                    'n_'+arg:'0','rank_'+arg:'0'})
            call=abi['symbol']+'('+','.join(mapping[n] for n in re.findall(r'\barg_(\w+)\b',params))+');'
            constructor=(fixture.ROOT/'include/scifort_generated_elementwise_tokens.h').read_text()
            params=re.search(r'void scifort_elementwise_token_argument_from_identifiers\(([^;]+)\);',constructor)[1]
            def construct(destination,tokens,shape,count,rank):
                args=dict(destination=destination,tokens=tokens,token_shape=shape,n=count,
                          ndim=rank,status='&status')
                return 'scifort_elementwise_token_argument_from_identifiers('+','.join(
                    args[n] for n in re.findall(r'\barg_(\w+)\b',params))+');'
            decode=(['int r=p[2*j],c=p[2*j+1];',
                     'if((r!=INT_MIN&&r!=INT_MAX)||(c!=11&&c!=22&&c!=33)){return 19;}',
                     'double target=(r==INT_MIN?.1:.2)+c/11;'] if mode=='typed' else
                    ['int r=p[2*j],c=p[2*j+1];',
                     'if((r!=1&&r!=2)||c<1||c>3){return 19;}',
                     'double target=(r==1?.1:.2)+c;'])
            expression='d' if method%2==0 else 'd*d'
            lines=['#include "'+header.name+'"',
                '#include "scifort_generated_elementwise_token_ownership.h"',
                '#include "scifort_generated_elementwise_tokens.h"',
                '#include <stddef.h>','#include <limits.h>',
                'static int objective(int n,const double*x,int rows,int cols,const int*p,int m,double*y,void*context){',
                'if(*(int*)context){return 17;}if(rows!=2||cols!=n||m!=n){return 18;}',
                'for(int j=0;j<n;j++){',*decode,'double d=x[j]-target;y[j]='+expression+';}',
                'return 0;}',
                'int main(void){void*a=NULL,*b=NULL,*items[2];int status,used,n=6,failed=0;',
                'int grid[2]={2,3},row_shape[2]={2,1},col_shape[1]={3};',
                'int row[2]={INT_MIN,INT_MAX},col[3]={11,22,33};',
                'double bracket[18],initial[6],dummy[1]={0};',
                'double '+','.join(field+'[6]' for field in reals)+';',
                'int '+','.join(field+'[6]' for field in fields if field in integers)+';',
                'scifort_elementwise_token_argument_create(&a,&status);if(status){return 1;}',
                'scifort_elementwise_token_argument_create(&b,&status);if(status){return 2;}',
                construct('a','row','row_shape','2','2'),'if(status){return 3;}',
                construct('b','col','col_shape','3','1'),'if(status){return 4;}',
                'items[0]=a;items[1]=b;',
                'for(int j=0;j<6;j++){initial[j]='+('-5.' if method==2 else '0.')+';',
                ('bracket[2*j]=-5.;bracket[2*j+1]=5.;' if method==0 else
                 'bracket[3*j]=-10.;bracket[3*j+1]=0.;bracket[3*j+2]=10.;'),'}',
                '(void)initial;(void)bracket;',call,
                'if(status||used!=6){return 5;}',
                'for(int j=0;j<6;j++){if(!success[j]||native_status[j]){return 6;}}',
                'failed=1;used=-72;'+reals[0]+'[0]=-71.;',call,
                'if(status!=8||used!=-72||'+reals[0]+'[0]!=-71.){return 7;}',
                'failed=0;n=INT_MAX;',call,
                'if(status!=9||used!=-72||'+reals[0]+'[0]!=-71.){return 8;}',
                'scifort_elementwise_token_argument_destroy(&a,&status);if(status){return 9;}',
                'scifort_elementwise_token_argument_destroy(&b,&status);if(status){return 10;}',
                'return 0;}']
            source=self.folder/(name+'-client.c')
            source.write_text('\n'.join(lines)+'\n',encoding='ascii')
            for compiler,standard in (('gcc','c11'),('g++','c++11')):
                if not shutil.which(compiler):continue
                exe=self.folder/(name+'-'+compiler+'.exe')
                fixture.run([compiler,'-std='+standard,'-pedantic-errors','-Wall','-Wextra','-Werror',
                    '-I',fixture.ROOT/'include',source,self.path,'-o',exe],cwd=self.folder)
                fixture.run([exe],cwd=self.folder,env=self.environment)


if __name__=='__main__':unittest.main(verbosity=2)
