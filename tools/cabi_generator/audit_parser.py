# SPDX-License-Identifier: MIT
"""Non-executable syntax projection for inventory and reviewed forwarding interfaces.

Projected numerical bodies must never be emitted or compiled. The C emitter
does not use this projection: public interfaces require directly parsed F2008
syntax, with a separate explicit opt-in for omitting internal implementations.
"""
from __future__ import annotations
import re
from fparser.common.readfortran import FortranStringReader
from fparser.two import Fortran2003 as F
from fparser.two import Fortran2008 as F08
from fparser.two.parser import ParserFactory
from fparser.two.utils import NoMatchError
import generation_cache

RANK_MARKER = 'scifort_audit_assumed_rank_extent'
STOP_MARKER = 'scifort_audit_quiet_stop'
ATAN_MARKER = 'scifort_audit_two_argument_atan'


def logical_spelling(item, line):
    """Restore labels and construct names split off by the logical-line reader."""
    if getattr(item, 'name', None):
        line = item.name + ': ' + line
    if getattr(item, 'label', None) is not None:
        line = str(item.label) + ' ' + line
    return line


def masked(text):
    """Blank quoted literals, honoring doubled delimiters and preserving positions."""
    out, quote, i = list(text), None, 0
    while i < len(text):
        c = text[i]
        if quote:
            out[i] = ' '
            if c == quote:
                if i+1 < len(text) and text[i+1] == quote:
                    i += 1
                    out[i] = ' '
                else:
                    quote = None
        elif c in ("'", '"'):
            quote = c
            out[i] = ' '
        i += 1
    return ''.join(out)


def project(text):
    """Preserve declarations/call expressions, recording every supported projection.

    SELECT RANK branches become SELECT CASE branches for a named selector.
    A named association retains its lexical scope through ASSOCIATE.
    No overload/rank selection is performed. Assumed rank gets a unique extent
    marker that audit metadata must restore to rank=None, shape='..'.
    """
    if any(re.search(r'\b'+name+r'\b', masked(text), re.I)
           for name in (RANK_MARKER, STOP_MARKER, ATAN_MARKER)):
        raise ValueError('source collides with reserved audit projection marker')
    lines, features, selects = [], set(), []
    for item in generation_cache.logical_lines(text):
        line = getattr(item, 'line', '')
        if not line:
            continue
        code = masked(line)
        binding = re.fullmatch(
            r'(\s*procedure(?:\s*\([^)]*\))?\s*(?:,.*?)?\s*::\s*)'
            r'([a-z]\w*(?:\s*=>\s*[a-z]\w*)?(?:\s*,\s*[a-z]\w*(?:\s*=>\s*[a-z]\w*)?)+)\s*',
            code,re.I)
        if binding:
            statements=[line[:binding.start(2)]+name.strip() for name in line[binding.start(2):].split(',')]
            try:
                for statement in statements:F.Specific_Binding(statement)
            except NoMatchError:
                pass
            else:
                lines.extend(logical_spelling(item,statement) for statement in statements)
                features.add('multiple_type_bound_bindings')
                continue
        if re.match(r'^\s*generic\b.*?::.*?=>',code,re.I) and re.search(r'(?<! )=>|=>(?! )',code):
            line=re.sub(r'\s*=>\s*',' => ',line)
            features.add('type_bound_generic_spacing')
        code = masked(line)
        if re.search(r'\(\s*\.\.\s*\)', code):
            if not re.match(r'^\s*(real|integer|complex|logical|character|type|class)\b', code, re.I):
                raise ValueError('assumed rank outside a supported type declaration')
            spans = list(re.finditer(r'\(\s*\.\.\s*\)', code))
            for match in reversed(spans):
                line = line[:match.start()]+'('+RANK_MARKER+')'+line[match.end():]
            try:
                F08.Type_Declaration_Stmt(line)
            except NoMatchError as error:
                raise ValueError('unsupported assumed-rank declaration') from error
            features.add('assumed_rank')
        code = masked(line)
        # F2018 permits recursive elemental procedures; the F2008 parser does
        # not. Inventory uses neither execution semantics nor prefix purity.
        # Retain the declaration and expose the non-executable projection.
        function = re.match(r'^\s*(.*?)\bfunction\s+[a-z]\w*\s*\(', code, re.I)
        if function and re.search(r'\belemental\b', function[1], re.I):
            recursive = re.search(r'\brecursive\b\s*', function[1], re.I)
            if recursive:
                start = function.start(1) + recursive.start()
                end = function.start(1) + recursive.end()
                line = line[:start] + line[end:]
                features.add('recursive_elemental_prefix')
                code = masked(line)
        if re.match(r'^\s*select\s+rank\b', code, re.I):
            match = re.fullmatch(r'\s*select\s+rank\s*\(\s*'
                                r'(?:([a-z]\w*)\s*=>\s*)?([a-z]\w*)\s*\)\s*', code, re.I)
            if not match:
                raise ValueError('SELECT RANK requires a simple named selector for audit projection')
            if match[1]:
                lines.append('associate (' + match[1] + ' => ' + match[2] + ')')
                features.add('select_rank_association')
                # The original construct name belongs to END SELECT, not the
                # extra ASSOCIATE construct introduced for lexical scope.
                line = 'select case (0)'
                selects.append('rank_association')
            else:
                line = 'select case (0)'
                selects.append('rank')
            features.add('select_rank_all_branches')
        elif selects and selects[-1] in ('rank', 'rank_association') and re.fullmatch(r'\s*rank\s*\(\s*(\d+|\*)\s*\)\s*', code, re.I):
            value = re.search(r'\((.*?)\)', code).group(1).strip()
            line = 'case ('+('-1' if value == '*' else value)+')'
        elif selects and selects[-1] in ('rank', 'rank_association') and re.fullmatch(r'\s*rank\s+default\s*', code, re.I):
            line = 'case default'
        elif re.match(r'^\s*select\s*(case|type)\b', code, re.I):
            selects.append('ordinary')
        elif re.match(r'^\s*end\s*select\b', code, re.I) and selects:
            if selects.pop() == 'rank_association':
                lines.append(logical_spelling(item, line))
                lines.append('end associate')
                continue
        code = masked(line)
        stop = re.search(r'\berror\s+stop\b', code, re.I)
        quiet = re.search(r',\s*quiet\s*=', code, re.I) if stop else None
        if quiet and quiet.start() > stop.end():
            arguments = line[stop.end():quiet.start()].strip()
            quiet_value = line[quiet.end():].strip()
            line = line[:stop.start()]+'call '+STOP_MARKER+'('+((arguments+', ') if arguments else '')+quiet_value+')'
            features.add('quiet_error_stop')
        code = masked(line)
        edits = []
        for match in re.finditer(r'\batan\s*\(', code, re.I):
            prefix = code[:match.start()].rstrip()
            if prefix.endswith('%') or re.search(r'\b(function|subroutine)\s*$', prefix, re.I):
                continue
            depth, commas = 1, 0
            for c in code[match.end():]:
                if c in '([':
                    depth += 1
                elif c in ')]':
                    depth -= 1
                    if depth == 0:
                        break
                elif c == ',' and depth == 1:
                    commas += 1
            if depth == 0 and commas == 1:
                edits.append((match.start(), match.start()+4))
        for start, end in reversed(edits):
            line = line[:start]+ATAN_MARKER+line[end:]
            features.add('two_argument_atan')
        lines.append(logical_spelling(item, line))
    return '\n'.join(lines)+'\n', sorted(features)


def literal_tables(text):
    """Omit only long, literal integer PARAMETER vector values, never declarations.

    Audits record declarations/calls, not parameter values. Keeping thousands
    of literal-value AST nodes has no inventory benefit. Nonliteral expressions
    (including function calls), multiple entities and scalar initializers stay.
    """
    if not re.search(r'\binteger[^\n]*\bparameter[^\n]*::[^\n]*=\s*\[', text, re.I):
        return text, False
    ParserFactory().create(std='f2008')
    lines, changed = [], False
    literal = r'[+-]?\d+(?:_[a-z0-9_]+)?'
    for item in generation_cache.logical_lines(text):
        line = getattr(item, 'line', '')
        match = re.fullmatch(r'(\s*integer\b.*?::\s*[a-z]\w*\s*\([^=]*\)\s*)=\s*'
                             r'\[\s*'+literal+r'(?:\s*,\s*'+literal+r')*\s*\]\s*', line, re.I)
        if match and len(line) > 1024:
            replacement = match.group(1)+'=0'
            try:
                declaration = F.Type_Declaration_Stmt(replacement)
            except NoMatchError:
                pass
            else:
                attrs = declaration.items[1]
                if attrs and 'parameter' in {str(a).lower() for a in attrs.items}:
                    line, changed = replacement, True
        if line:
            lines.append(logical_spelling(item, line))
    return ('\n'.join(lines)+'\n', True) if changed else (text, False)


def parse_standard(text):
    parser = ParserFactory().create(std='f2008')
    generation_cache.note_parse()
    return parser(FortranStringReader(text, include_dirs=[]))


def parse(text):
    """Return an audit AST plus a visible list of syntax projections."""
    parser = ParserFactory().create(std='f2008')
    projected, features = project(text)
    generation_cache.note_parse()
    tree = parser(FortranStringReader(projected, include_dirs=[]))
    return tree, features


def arguments(node, describe):
    result = describe(node)
    for arg in result:
        if arg['shape'] == RANK_MARKER:
            arg.update(rank=None, shape='..', assumed_rank=True)
    return result
