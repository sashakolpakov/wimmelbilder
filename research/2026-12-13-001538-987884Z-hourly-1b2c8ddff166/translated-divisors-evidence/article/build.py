from pathlib import Path
import re, subprocess, hashlib
from pypdf import PdfReader

folder = Path(__file__).resolve().parent
stem = 'the-divisor-relation-lattice-of-translated-quadratics'
source = (folder / (stem + '.md')).read_text()
title, author, body = source.split('\n\n', 2)
assert author == 'Alexander Kolpakov — Thanksgiving 2026'
body = subprocess.check_output(['pandoc','--from','markdown+tex_math_single_backslash+tex_math_dollars+raw_tex',
                                '--to','latex','--top-level-division=section','--shift-heading-level-by=-1',
                                '--wrap=none'],input=body.encode()).decode()
preamble = r'''\documentclass[11pt]{article}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern,amsmath,amssymb,mathtools,microtype}
\usepackage[margin=1in]{geometry}
\usepackage{xcolor}
\usepackage[breaklinks=true,colorlinks=true,linkcolor=black,urlcolor=blue!55!black]{hyperref}
\newcommand{\tightlist}{\setlength{\itemsep}{0pt}\setlength{\parskip}{0pt}}
\setlength{\emergencystretch}{3em}
'''
preamble += '\\title{' + title[2:] + '}\n\\author{Alexander Kolpakov --- Thanksgiving 2026}\n\\date{}\n\\begin{document}\n\\maketitle\n'
out=folder/(stem+'.tex')
out.write_text(preamble+body+'\n\\end{document}\n')
with (folder/'build.log').open('w') as log:
    subprocess.run(['latexmk','-pdf','-interaction=nonstopmode','-halt-on-error',out.name],cwd=folder,
                   stdout=log,stderr=subprocess.STDOUT,check=True)
log=(folder/(stem+'.log')).read_text()
assert not re.search(r'Overfull|undefined references|Undefined control sequence',log)
pdf=folder/(stem+'.pdf')
pages=PdfReader(pdf).pages
s=' '.join(p.extract_text() for p in pages)
for term in ('Alexander Kolpakov','Thanksgiving 2026','translates','idempotent','Fourier','squarefree','25,960'):
    assert term in s,term
subprocess.run(['gs','-q','-dBATCH','-dNOPAUSE','-sDEVICE=nullpage',str(pdf)],check=True)
for p in (out,pdf):
    print(p.name,len(p.read_bytes()),hashlib.sha256(p.read_bytes()).hexdigest())
print(len(pages),'pages')
