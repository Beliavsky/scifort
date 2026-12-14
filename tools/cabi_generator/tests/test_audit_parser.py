# SPDX-License-Identifier: MIT
"""Audit-only compatibility projections, exact metadata and conservative branch visits."""
import sys
import unittest
from pathlib import Path
import test_api_audit as fixtures
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import audit
import audit_parser
import generate


class ProjectionTests(unittest.TestCase):
    setUp = fixtures.AuditTests.setUp

    def test_multiple_bound_names_and_generic_spacing_preserve_declarations(self):
        from fparser.two import Fortran2003 as F
        from fparser.two.utils import walk
        source='''module providers
implicit none
type,public::worker
contains
 procedure,private :: first, second=>second_impl
 generic,public::evaluate=>first,second
end type
contains
subroutine first(self,x)
 class(worker)::self
 integer::x
end subroutine
subroutine second_impl(self,x)
 class(worker)::self
 real::x
end subroutine
end module
'''
        tree,features=audit_parser.parse(source)
        self.assertEqual(features,['multiple_type_bound_bindings','type_bound_generic_spacing'])
        bindings=list(walk(tree,F.Specific_Binding))
        self.assertEqual([(str(n.items[3]).lower(),str(n.items[4]).lower()) for n in bindings],
                         [('first','none'),('second','second_impl')])
        generic=next(iter(walk(tree,F.Generic_Binding)))
        self.assertEqual([str(n).lower() for n in generic.items[2].items],['first','second'])
        self.assertEqual(str(generic.items[0]).lower(),'public')
        self.assertTrue(all('private' in str(n.items[1]).lower() for n in bindings))

    def test_procedure_pointer_components_are_not_projected_as_bound_methods(self):
        source='''module providers
implicit none
type,public::worker
 procedure(),pointer,nopass::first=>null(),second=>null()
end type
end module
'''
        _,features=audit_parser.parse(source)
        self.assertNotIn('multiple_type_bound_bindings',features)
    def fixture(self, declarations, body):
        self.source.write_text("""module example_arithmetic
use helpers, only: first, second, quiet_value, atan
implicit none
private
public :: evaluate
contains
subroutine evaluate(b)
"""+declarations+"""
"""+body+"""
end subroutine
end module
""")

    def test_assumed_rank_and_all_branches_keep_original_metadata(self):
        self.fixture('real, intent(in), optional :: b(..)', """select rank (b)
rank (0)
call first(b)
rank (1)
select case (size(b))
case (0)
call first(0.0)
case default
call second(b)
end select
rank default
call second(0.0)
end select""")
        result = audit.source_summary(self.source, self.root)
        self.assertNotIn('error', result)
        self.assertEqual(result['syntax_projections'], ['assumed_rank', 'select_rank_all_branches'])
        module = result['modules'][0]
        arg = module['procedures'][0]['arguments'][0]
        self.assertEqual((arg['rank'],arg['shape'],arg['assumed_rank'],arg['optional']),
                         (None,'..',True,True))
        self.assertEqual(module['calls']['evaluate'], [['helpers','first'],['helpers','second']])
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source, 'example_arithmetic')
        self.assertIn('b(..)', self.source.read_text())

    def test_quiet_stop_preserves_condition_code_and_quiet_expression_calls(self):
        self.fixture('real, intent(in) :: b(:)', """if (size(b) == 0) error stop 'atan(1,2), quiet=fake()', quiet=quiet_value()
call first(b)""")
        result = audit.source_summary(self.source,self.root)
        self.assertNotIn('error',result)
        self.assertEqual(result['syntax_projections'], ['quiet_error_stop'])
        self.assertEqual(result['modules'][0]['calls']['evaluate'],
                         [['helpers','first'],['helpers','quiet_value']])

    def test_contiguous_target_assumed_rank_preserves_attributes(self):
        self.fixture('real, contiguous, target, intent(in), optional :: b(..)',
                     'call first(b)')
        original=self.source.read_bytes()
        result=audit.source_summary(self.source,self.root)
        self.assertNotIn('error',result)
        argument=result['modules'][0]['procedures'][0]['arguments'][0]
        self.assertEqual((argument['rank'],argument['shape'],argument['assumed_rank']),
                         (None,'..',True))
        self.assertEqual(set(argument['attributes']),{'contiguous','target','intent(in)','optional'})
        self.assertEqual(self.source.read_bytes(),original)
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source,'example_arithmetic')

    def test_named_loops_and_statement_labels_survive_projection(self):
        self.fixture('real, contiguous, target, intent(in) :: b(..)',
                     'outer: do\ncall first(b)\nexit outer\nend do outer\n100 continue')
        original=self.source.read_bytes()
        projected,features=audit_parser.project(self.source.read_text())
        self.assertIn('outer: do',projected)
        self.assertIn('100 continue',projected)
        result=audit.source_summary(self.source,self.root)
        self.assertNotIn('error',result)
        self.assertEqual(result['modules'][0]['calls']['evaluate'],[['helpers','first']])
        self.assertEqual(self.source.read_bytes(),original)

    def test_two_argument_atan_restores_imported_name_and_preserves_other_calls(self):
        self.fixture('real, intent(in) :: b(..)\nreal :: x',
                     'x = atan(first(b), second(b))')
        result = audit.source_summary(self.source,self.root)
        self.assertNotIn('error',result)
        self.assertEqual(result['syntax_projections'], ['assumed_rank', 'two_argument_atan'])
        self.assertEqual(result['modules'][0]['calls']['evaluate'],
                         [['helpers','atan'],['helpers','first'],['helpers','second']])

    def test_literals_and_identifier_prefixes_do_not_trigger_projection(self):
        text = "module x\nimplicit none\ncharacter(*),parameter :: s='atan(1,2), quiet=.true.'\nend module\n"
        _, features = audit_parser.project(text)
        self.assertEqual(features, [])

    def test_select_rank_alias_preserves_scope_and_all_nested_branches(self):
        self.fixture('real, intent(in) :: b(..)',
                     '''outer: select rank (first => b)
rank (1)
call second(first(1))
select rank (inner => b)
rank (0)
call second(inner)
rank default
continue
end select
rank default
continue
end select outer
call first(b)''')
        original = self.source.read_bytes()
        result = audit.source_summary(self.source,self.root)
        self.assertNotIn('error', result)
        self.assertEqual(result['syntax_projections'],
                         ['assumed_rank', 'select_rank_all_branches', 'select_rank_association'])
        self.assertEqual(result['modules'][0]['calls']['evaluate'],
                         [['helpers', 'first'], ['helpers', 'second']])
        self.assertEqual(self.source.read_bytes(), original)
        with self.assertRaises(generate.FortranSyntaxError):
            generate.public_api(self.source, 'example_arithmetic')

    def test_select_rank_alias_does_not_invent_imported_calls(self):
        self.fixture('real, intent(in) :: b(..)\nreal :: value',
                     'select rank (first => b)\nrank (1)\nvalue=first(1)\nrank default\ncontinue\nend select')
        result = audit.source_summary(self.source, self.root)
        self.assertNotIn('error', result)
        self.assertEqual(result['modules'][0]['calls']['evaluate'], [])

    def test_complex_select_rank_selector_remains_an_explicit_error(self):
        self.fixture('real, intent(in) :: b(..)',
                     'select rank (alias => b%values)\nrank default\ncontinue\nend select')
        result = audit.source_summary(self.source, self.root)
        self.assertIn('simple named selector',result['error'])

    def test_recursive_elemental_prefix_retains_arguments_and_calls(self):
        for prefix in ('elemental recursive', 'pure elemental recursive',
                       'recursive pure elemental', 'impure recursive elemental'):
            self.source.write_text('''module example_arithmetic
use helpers, only: first
implicit none
private
public :: evaluate
contains
    ''' + prefix + ''' logical function evaluate(b) result(y)
real, intent(in) :: b
y=first(b)>0
end function
end module
''')
            with self.subTest(prefix=prefix):
                original = self.source.read_bytes()
                result = audit.source_summary(self.source, self.root)
                self.assertNotIn('error', result)
                self.assertEqual(result['syntax_projections'], ['recursive_elemental_prefix'])
                module = result['modules'][0]
                self.assertEqual(module['calls']['evaluate'], [['helpers', 'first']])
                self.assertEqual(module['procedures'][0]['arguments'][0]['name'], 'b')
                self.assertEqual(self.source.read_bytes(), original)
                with self.assertRaises(generate.FortranSyntaxError):
                    generate.public_api(self.source, 'example_arithmetic')

    def test_default_public_inventory_honors_private_and_only_imports(self):
        self.source.write_text("""module facade
use imported, only: renamed => original
use unknown_exports
implicit none
private :: hidden
integer, parameter :: known=1, hidden=2
contains
function evaluate() result(y)
real :: y
y=1.0
end function
end module
""")
        result = audit.report([self.source], [], self.root)
        self.assertFalse(result['incomplete'])
        rows = {r['procedure']:r for r in result['procedures']}
        self.assertEqual(set(rows), {'evaluate','known','renamed'})
        self.assertEqual(rows['renamed']['classification'],'unresolved_export')
        with self.assertRaisesRegex(ValueError,'private-by-default'):
            generate.public_api(self.source,'facade')

    def test_marker_collision_and_unrecognized_syntax_stay_incomplete(self):
        self.fixture('real :: b(..)\ninteger :: '+audit_parser.RANK_MARKER,'continue')
        self.assertIn('reserved audit',audit.source_summary(self.source,self.root)['error'])

    def test_literal_table_values_are_omitted_without_losing_declarations_or_calls(self):
        values = ','.join(str(i) for i in range(512))
        text = 'module tables\nimplicit none\nprivate\npublic :: data,evaluate\n'
        text += 'integer, parameter :: data(512)=['+values+']\ncontains\n'
        text += 'function evaluate(x) result(y)\nreal,intent(in)::x(:)\nreal::y\ny=sum(x)\nend function\nend module\n'
        self.source.write_text(text)
        projected,changed = audit_parser.literal_tables(text)
        self.assertTrue(changed)
        self.assertIn('data(512)=0',projected)
        summary = audit.source_summary(self.source,self.root)
        self.assertEqual(summary['syntax_projections'],['integer_literal_values_omitted'])
        rows = {r['procedure']:r for r in summary['modules'][0]['procedures']}
        self.assertEqual(set(rows),{'data','evaluate'})
        self.assertEqual(rows['evaluate']['arguments'][0]['shape'],':')
        self.assertEqual(self.source.read_text(),text)

    def test_nonliteral_initializers_and_scalar_values_are_never_omitted(self):
        text = 'module tables\nimplicit none\ninteger,parameter::a(2048)=[build_table()]\n'
        text += 'integer,parameter::n=2048\nend module\n'
        self.assertEqual(audit_parser.literal_tables(text),(text,False))


if __name__ == '__main__':
    unittest.main()
