# SPDX-License-Identifier: MIT
"""Fold generated free-form statements without splitting quoted tokens."""
import re


def mask(line):
    output=list(line);quote=None;i=0
    while i<len(line):
        char=line[i]
        if quote:
            output[i]='~'
            if char==quote:
                if i+1<len(line) and line[i+1]==quote:
                    output[i+1]='~';i+=1
                else:quote=None
        elif char in "\"'":quote=char;output[i]='~'
        elif char=='!':return ''.join(output[:i]),line[i:]
        i+=1
    if quote:raise ValueError('cannot fold an unterminated generated literal')
    return ''.join(output),''


def doc_parts(text,width):
    while len(text)>width:
        ends=[m.end() for m in re.finditer(r'[,;]|\s+',text[:width])]
        if not ends:raise ValueError('generated comment contains an unbreakable token')
        end=ends[-1]
        yield text[:end].rstrip()
        text=text[end:].lstrip()
    if text:yield text


def fold(lines,limit=132):
    """Preserve short lines byte-for-byte; fold long code and readable comments.

    Structured documentation assertions remain single physical lines. Quotes,
    doubled delimiters and commas inside literals never become split points.
    """
    if type(limit) is not int or limit<60:raise ValueError('free-form limit must be at least 60')
    result=[]
    for line in lines:
        if len(line)<=limit:result.append(line);continue
        masked,comment=mask(line)
        if comment.startswith('!! @'):
            raise ValueError('structured annotations must fit one physical line')
        code=line[:len(masked)].rstrip();indent=line[:len(line)-len(line.lstrip())]
        width=min(100,limit-4) if comment else limit
        while len(code)>width:
            visible,_=mask(code)
            minimum=len(indent)+(6 if code.startswith(indent+'    & ') else 0)
            points=[i+1 for i,c in enumerate(visible[:width-2]) if c==',']
            if not points:
                points=[i for i,c in enumerate(visible[:width-2])
                        if c.isspace() and i>minimum and code[i].isspace()]
            if not points:raise ValueError('generated statement contains an unbreakable token')
            end=points[-1]
            result.append(code[:end].rstrip()+' &')
            code=indent+'    & '+code[end:].lstrip()
        if code:result.append(code)
        if comment:
            marker='!!' if comment.startswith('!!') else '!'
            text=comment[len(marker):].strip()
            if code:
                available=limit-len(result[-1])-len(marker)-2
                if available>=12:
                    first=next(doc_parts(text,available))
                    result[-1]+=' '+marker+' '+first
                    text=text[len(first):].lstrip()
                else:result[-1]+=' '+marker
            prefix=indent+marker+' '
            result.extend(prefix+part for part in doc_parts(text,limit-len(prefix)))
    if any(len(line)>limit for line in result):raise ValueError('generated free-form line exceeds its limit')
    return result
