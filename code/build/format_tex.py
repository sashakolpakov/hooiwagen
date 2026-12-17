from pathlib import Path
import re

def format_tex(s):
 s=re.sub(r'([_^])(\\(?:mathbb|mathcal|mathsf|mathfrak|mathrm)\s+[A-Za-z])',r'\1{\2}',s)
 # Use the font's bold italic Unicode letters for single bold vector symbols.
 s=re.sub(r'\\boldsymbol\s*(?:\{([A-Za-z])\}|([A-Za-z])(?![A-Za-z]))',
          lambda m:r'\symbfit{'+(m[1] or m[2])+'}',s)
 # Group argument-free math symbols used as scripts for unicode-math.
 symbols='triangle|star|bullet|circ|perp|top|bot|infty|ast|diamond|square|flat|sharp|times|pm|mp|oplus|otimes|dagger|ddagger'
 s=re.sub(r'([_^])(\\(?:'+symbols+r'))(?![A-Za-z])',r'\1{\2}',s)
 opts='Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic'
 s=s.replace(r'\setmainfont[]{STIX Two Text}',r'\setmainfont['+opts+r']{texgyrepagella}')
 s=s.replace(r'\babelfont{rm}[]{STIX Two Text}',r'\babelfont{rm}['+opts+r']{texgyrepagella}')
 # Break long printed receipt hashes; the negative slash guard preserves URLs.
 s=re.sub(r'(?<![/a-f0-9])([a-f0-9]{40,64})(?![A-Za-z0-9])',lambda m:r'\allowbreak{}'.join(m[1][i:i+8] for i in range(0,len(m[1]),8)),s)
 s=re.sub(r'(?:[A-Z0-9]+\\_){2,}[A-Z0-9]+(?:\.md)?',lambda m:m[0].replace(r'\_',r'\_\allowbreak{}'),s)
 return s.replace('\\ \n', '\\ %\n')

if __name__=='__main__':
 import sys
 p=Path(sys.argv[1]);p.write_text(format_tex(p.read_text()))
