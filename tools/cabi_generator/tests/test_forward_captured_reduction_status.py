# SPDX-License-Identifier: MIT
"""Optional scalar reductions retain absence and gate owned-result replacement."""
import forward_vector_reductions
import test_forward_captured_array_status as fixture


class CapturedReductionTests(fixture.CapturedStatusTests):
    reduction=True

    def setUp(self):
        super().setUp()
        text=self.native.read_text()
        text=text.replace('build,shifted,build_callback',
                          'build,shifted,build_callback,build_reduction')
        text=text.replace('type :: payload','''abstract interface
 function reducer(x) result(value)
  import c_double
  implicit none
  real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
  real(c_double)::value !! scalar reduction
 end function reducer
end interface
type :: payload''')
        text=text.rsplit('end module',1)[0]+'''recursive function build_reduction(x,transform) result(out)
 real(c_double),intent(in)::x(:) !! shape (n); n=size(x)>=0
 procedure(reducer),optional::transform !! optional synchronous reduction
 type(counter)::out
 real(c_double)::value
 value=sum(x)
 if(present(transform))then
  value=transform(x)
  value=transform(x)
 end if
 out%position=int(value)
 out%storage%data=[value]
 out%result_status=0
end function build_reduction
end module
'''
        self.native.write_text(text,encoding='ascii')
        for entry in self.bridge['entries']:
            if entry['target']!='build_callback':continue
            entry['target']='build_reduction'
            rule=entry['callback_adapters']['transform']
            rule.pop('arguments')
            rule.update(mode='vector_reduction',interface='reducer',pure=False,
                        category='real',result_category='real')
            policy=self.config['subroutines'][entry['name']]['callbacks']['transform']
            policy['interface']=forward_vector_reductions.captured_interface_name()
        self.emit()
