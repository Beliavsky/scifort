# SPDX-License-Identifier: MIT
"""Opt-in omission of internal implementations, preserving public syntax/line spans."""
import re
from fparser.common.readfortran import FortranStringReader
from fparser.two import Fortran2003 as F
from fparser.two.parser import ParserFactory
from fparser.two.utils import NoMatchError
import generation_cache


def parse(path,module,names):
    # Statement matching below also needs fparser's initialized grammar classes.
    parser=ParserFactory().create(std='f2008')
    if (not isinstance(names,list) or not names
            or any(not isinstance(n,str) or not re.fullmatch(r'[a-z][a-z0-9_]{0,62}',n) for n in names)
            or len(set(names))!=len(names)):
        raise ValueError('omit_internal_implementations requires distinct procedure names')
    text=path.read_text(encoding='utf-8')
    if not generation_cache.cacheable_source(text):
        raise ValueError('internal implementation omission requires plain source without includes')
    lines=text.splitlines(keepends=True);active=None;stack=[];omitted=set();skip=None
    for item in generation_cache.logical_lines(text):
        line=getattr(item,'line','').strip()
        if not line:continue
        if skip is not None:
            if re.fullmatch(r'end\s+(subroutine|function)\s+'+re.escape(skip),line,re.I):
                skip=None;stack.pop()
            else:
                if re.match(r'end\s*module\b',line,re.I):
                    raise ValueError('omitted internal body needs a named parent END statement')
                for i in range(item.span[0]-1,item.span[1]):lines[i]='\n'
            continue
        m=re.fullmatch(r'module\s+(\w+)',line,re.I)
        if m:active=m[1].lower();stack=[];continue
        if re.match(r'end\s*module\b',line,re.I):active=None;stack=[];continue
        if active!=module:continue
        if re.fullmatch(r'end\s+(subroutine|function)(?:\s+\w+)?',line,re.I):
            if stack:stack.pop()
            continue
        if line.lower()=='contains' and len(stack)==1 and stack[0] in names:
            skip=stack[0];omitted.add(skip)
            for i in range(item.span[0]-1,item.span[1]):lines[i]='\n'
            continue
        for cls in (F.Subroutine_Stmt,F.Function_Stmt):
            try:node=cls(line)
            except NoMatchError:continue
            stack.append(str(node.items[1]).lower());break
    if skip is not None or omitted!=set(names):
        raise ValueError('every omitted parent needs one internal implementation and a named END statement')
    generation_cache.note_parse()
    return parser(FortranStringReader(''.join(lines)))
