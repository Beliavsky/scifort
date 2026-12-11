# SPDX-License-Identifier: MIT
"""Per-procedure descriptions must not change executable adapters or leak scope."""
import copy
import unittest
from test_shape_contracts import ShapeContractTests as _Fixture
import generate


class EntryArgumentDocTests(unittest.TestCase):
    setup_fixture = _Fixture.setUp

    def setUp(self):
        self.setup_fixture()
        text = self.source.read_text()
        start = text.index('    pure subroutine row_sums(')
        end = text.index('    end subroutine row_sums',start)+len('    end subroutine row_sums')
        other = text[start:end].replace('row_sums','row_sums_other')
        text = text.replace('public :: row_sums','public :: row_sums, row_sums_other')
        self.source.write_text(text.replace('end module example_arrays',other+'\nend module example_arrays'))
        self.config['subroutines']['row_sums_other'] = copy.deepcopy(self.config['subroutines']['row_sums'])
        self.config['subroutines']['row_sums_other']['symbol'] = 'example_row_sums_other'

    @staticmethod
    def executable(text):
        return '\n'.join(line.split('!',1)[0].rstrip() for line in text.splitlines()
                         if line.split('!',1)[0].strip())

    def test_scoped_comments_markdown_and_unchanged_code(self):
        baseline = generate.generate(self.config,self.root)
        self.assertEqual(baseline,generate.generate(self.config,self.root))
        global_docs = copy.deepcopy(self.config['argument_docs'])
        self.config['subroutines']['row_sums']['argument_docs'] = dict(
            a='shape (nrows,ncols); First procedure observations',ncols='first procedure batch width')
        self.config['subroutines']['row_sums_other']['argument_docs'] = dict(a='Second | independent observations')
        result = generate.generate(self.config,self.root)
        self.assertEqual(result,generate.generate(self.config,self.root))
        self.assertEqual(global_docs,self.config['argument_docs'])
        fortran = result[self.root/'array_api.f90']
        self.assertIn(':: a(nrows,ncols) !! First procedure observations',fortran)
        self.assertNotIn(':: a(nrows,ncols) !! shape (nrows,ncols)',fortran)
        self.assertIn('!! first procedure batch width',fortran)
        self.assertIn('!! Second | independent observations',fortran)
        self.assertIn('!! row-sum multiplier',fortran)
        self.assertEqual(self.executable(baseline[self.root/'array_api.f90']),self.executable(fortran))
        self.assertEqual(baseline[self.root/'array_api.h'],result[self.root/'array_api.h'])
        markdown = result[self.root/'shapes.md']
        first,second = markdown.split('## row_sums_other\n')
        self.assertIn('First procedure observations',first)
        self.assertNotIn('Second',first)
        self.assertIn(r'Second \| independent observations',second)
        self.assertNotIn('First procedure observations',second)

    def test_missing_global_description_can_be_supplied_per_entry(self):
        self.config['argument_docs'].pop('a')
        for index,name in enumerate(self.config['subroutines']):
            self.config['subroutines'][name]['argument_docs'] = dict(a=f'Observations for entry {index}')
        generate.generate(self.config,self.root)
        self.config['subroutines']['row_sums_other'].pop('argument_docs')
        with self.assertRaises(ValueError):
            generate.generate(self.config,self.root)

    def test_rejects_unused_or_malformed_overrides(self):
        policy = self.config['subroutines']['row_sums']
        for value in (None,[],{},dict(unknown='unused'),{1:'wrong key'},
                      *[dict(a=description) for description in
                        (None,[],True,1,'','   ','line\nbreak','line\rbreak','nul\0byte','caf\xe9')]):
            policy['argument_docs'] = value
            with self.assertRaises(ValueError):
                generate.generate(self.config,self.root)


del _Fixture
