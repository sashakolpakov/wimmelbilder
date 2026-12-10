#!/usr/bin/env python3
"""Generate a source, test, benchmark and report inventory without importing code."""
import ast
from pathlib import Path


ROOT=Path(__file__).resolve().parents[1]
SECTIONS=(('Source code','src'),('Tests','tests'),('Benchmarks and finite audits','benchmarks'),
          ('Reports','reports'),('PR drafts','pr-drafts'),('Tools','tools'))


def description(path):
    if path.suffix=='.py':
        try:
            text=ast.get_docstring(ast.parse(path.read_text()))
        except (SyntaxError,UnicodeDecodeError):text=None
        if text:
            return text.strip().splitlines()[0].replace('|','\\|')
        name=path.stem.removeprefix('test_').removeprefix('benchmark_').replace('_',' ')
        return ('Correctness checks for ' if path.name.startswith('test_') else 'Experiment: ')+name+'.'
    if path.suffix=='.cu':
        for line in path.read_text().splitlines():
            if line.strip().startswith('//'):
                return line.strip()[2:].strip().replace('|','\\|')
        return 'Optional CUDA experiment.'
    if path.suffix=='.md':
        for line in path.read_text().splitlines():
            if line.startswith('# '):return line[2:].strip().replace('|','\\|')
        return 'Research note.'
    if path.name=='requirements.txt':return 'Pinned dependencies for this experiment package.'
    return 'Research file.'


def main():
    lines=['# Research file index','',
           'This is a generated inventory of the organized local research files. '
           'For hypotheses, outcomes and limitations, start with the [overview](README.md).', '']
    total=0
    for title,sub in SECTIONS:
        files=sorted(p for p in (ROOT/sub).rglob('*') if p.is_file() and '__pycache__' not in p.parts)
        lines.extend([f'## {title}', '', '| File | Purpose |', '| --- | --- |'])
        for path in files:
            rel=path.relative_to(ROOT).as_posix()
            lines.append(f'| [{rel}]({rel}) | {description(path)} |')
            total+=1
        lines.append('')
    (ROOT/'FILE_INDEX.md').write_text('\n'.join(lines).rstrip()+'\n')
    print('Indexed',total,'files in',ROOT/'FILE_INDEX.md')


if __name__=='__main__':main()
