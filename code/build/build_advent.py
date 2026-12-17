#!/usr/bin/env python3
"""Typeset the working volume; performs no mathematical experiments."""
from pathlib import Path
import argparse, hashlib, json, re, subprocess
from format_tex import format_tex
from urllib.parse import quote

ap=argparse.ArgumentParser()
ap.add_argument('--source',type=Path,required=True)
ap.add_argument('--output',type=Path,required=True)
ap.add_argument('--tex-only',action='store_true')
args=ap.parse_args()
src=args.source.resolve(); out=args.output.resolve(); out.mkdir(parents=True,exist_ok=True)
files=re.findall(r'^\d+\. \[[^]]+\]\(([^)#]+\.md)\)',(src/'README.md').read_text(),re.M)
assert len(files)==47 and len(set(files))==47, 'Expected 47 ordered chapters'
base='https://github.com/sashakolpakov/hooiwagen/blob/main/'

def target(url):
    if re.match(r'[a-zA-Z]+:',url) or url.startswith('#'): return url
    if src.parent.name=='notes':
        path,sep,anchor=url.partition('#')
        resolved=(src/path).resolve()
        repo=src.parent.parent
        if resolved.is_relative_to(repo) and resolved.exists():
            return base+quote(resolved.relative_to(repo).as_posix())+(sep+anchor if sep else '')
    if url.startswith('../../research-audits/'): return base+'notes/research-audits/'+url[len('../../research-audits/'):]
    if url.startswith('../research-audits/'): return base+'notes/research-audits/'+url[len('../research-audits/'):]
    if url.startswith('../../'):
        return base+'notes/'+url[6:]
    if '/' not in url.split('#')[0] and url.split('#')[0].endswith('.md'):
        return base+'notes/advent-2026-working/'+url
    return url

def prepare(name,number=None):
    text=(src/name).read_text()
    # The individual notes carry bylines. The collected volume credits its title page.
    text=re.sub(r'\A(# [^\n]+\n)\n(?:\*\*)?Alexander Kolpakov — Advent 2026(?:\*\*)?\n',
                r'\1',text,count=1)
    title=re.search(r'^# (.+)$',text,re.M).group(1)
    title=re.sub(r'^Chapter 34\.\s*','',title)
    if name=='INTRODUCTION.md': title='Introduction and theorem statements'
    title=(f'{number}. ' if number else '')+title
    text=re.sub(r'^# .+$','# '+title,text,count=1,flags=re.M)
    text=re.sub(r'(\]\()([^\s)]+)(\))',lambda m:m[1]+target(m[2])+m[3],text)
    return text

front='''---
title: "Integral metrics, tensor tags, and exact lattice readout"
subtitle: "Quantum and classical algorithms for shortest vectors in structured lattices"
author: "Alexander Kolpakov — Advent 2026"
date: ""
lang: en
---

'''
body=front+prepare('RESULTS_AND_REMAINING_GAP.md')+'\n\n'+ '\n\n'.join(prepare(f,i+1) for i,f in enumerate(files))
md=out/'integral-metrics-and-exact-lattice-readout.md'; md.write_text(body)
header=out/'typesetting.tex'
header.write_text(r'''
\usepackage{fvextra}
\DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,breakanywhere,commandchars=\\\{\},fontsize=\small}
\RecustomVerbatimEnvironment{verbatim}{Verbatim}{breaklines,breakanywhere,fontsize=\small}
\usepackage{microtype}
\usepackage{newunicodechar}
\newunicodechar{≤}{\ensuremath{\leq}}
\newunicodechar{≥}{\ensuremath{\geq}}
\newunicodechar{∈}{\ensuremath{\in}}
\newunicodechar{∞}{\ensuremath{\infty}}
\newunicodechar{⇒}{\ensuremath{\Rightarrow}}
\newunicodechar{→}{\ensuremath{\to}}
\newunicodechar{⊂}{\ensuremath{\subset}}
\newunicodechar{⊆}{\ensuremath{\subseteq}}
\newunicodechar{−}{\ensuremath{-}}
\newunicodechar{√}{\ensuremath{\sqrt{\vphantom{x}}}}
\newunicodechar{𝒪}{\ensuremath{\mathcal O}}
\newunicodechar{□}{\ensuremath{\square}}
\emergencystretch=4em
\allowdisplaybreaks
% This open-any digital edition starts the body directly after the contents.
\let\cleardoublepage\clearpage
\AtBeginDocument{\hypersetup{breaklinks=true}}
''')
tex=out/'integral-metrics-and-exact-lattice-readout.tex'
cmd=['pandoc',str(md),'--from=markdown+tex_math_single_backslash+tex_math_dollars+autolink_bare_uris-fancy_lists','--to=latex','--standalone','--top-level-division=chapter','--toc','--toc-depth=1','--syntax-highlighting=none','--include-in-header='+str(header),'-V','documentclass=book','-V','classoption=openany','-V','fontsize=10pt','-V','geometry:margin=25mm','-V','mainfont=STIX Two Text','-V','mathfont=STIX Two Math','-V','monofont=Andale Mono','-V','colorlinks=true','-V','linkcolor=blue','-V','urlcolor=blue','-o',str(tex)]
subprocess.run(cmd,check=True)
text=tex.read_text()
text=re.sub(r'([_^])(\\(?:mathbb|mathcal|mathsf|mathfrak|mathrm)\s+[A-Za-z])',r'\1{\2}',text)
tex.write_text(format_tex(text))
# The generated .tex is standalone; Pandoc includes the typesetting header inline.
manifest={'title':'Integral metrics, tensor tags, and exact lattice readout','byline':'Alexander Kolpakov — Advent 2026','chapters':len(files),'sources':{f:hashlib.sha256((src/f).read_bytes()).hexdigest() for f in ['RESULTS_AND_REMAINING_GAP.md']+files}}
(out/'source-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
if not args.tex_only:
    with (out/'build-console.log').open('w') as log:
        subprocess.run(['latexmk','-xelatex','-interaction=nonstopmode','-halt-on-error',tex.name],cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
print(str(tex))
