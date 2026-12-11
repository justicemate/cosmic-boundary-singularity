"""Convert the exported Markdown of the CBS paper into a print-ready HTML file (MathML equations)."""
import re, html, sys

SRC, OUT = '../paper.md', 'paper.html'   # run from paper/build
md = open(SRC, encoding='utf-8').read()
if "## Author's revision notes" in md:
    md = md[:md.find("## Author's revision notes")].rstrip()

R = '<mo stretchy="false">(</mo>'; RC = '<mo stretchy="false">)</mo>'; SR = '<mo>(</mo>'; SRC = '<mo>)</mo>'
D = '<mi mathvariant="normal">Δ</mi>'
EQ = [
 '<mi>d</mi><msup><mi>s</mi><mn>2</mn></msup><mo>=</mo><mo>−</mo><msup><mi>c</mi><mn>2</mn></msup><mi>d</mi><msup><mi>t</mi><mn>2</mn></msup><mo>+</mo><mi>a</mi><msup><mrow>'+R+'<mi>t</mi>'+RC+'</mrow><mn>2</mn></msup><mrow><mo>[</mo><mfrac><mrow><mi>d</mi><msup><mi>r</mi><mn>2</mn></msup></mrow><mrow><mn>1</mn><mo>−</mo><msup><mi>r</mi><mn>2</mn></msup><mo>/</mo><msubsup><mi>R</mi><mi>c</mi><mn>2</mn></msubsup></mrow></mfrac><mo>+</mo><msup><mi>r</mi><mn>2</mn></msup><mi>d</mi><msup><mi mathvariant="normal">Ω</mi><mn>2</mn></msup><mo>]</mo></mrow><mo>,</mo><mspace width="2em"/><mn>0</mn><mo>≤</mo><mi>r</mi><mo>&lt;</mo><msub><mi>R</mi><mi>c</mi></msub>',
 '<mi>K</mi><mo>=</mo><msub><mi>R</mi><mrow><mi>μ</mi><mi>ν</mi><mi>ρ</mi><mi>σ</mi></mrow></msub><msup><mi>R</mi><mrow><mi>μ</mi><mi>ν</mi><mi>ρ</mi><mi>σ</mi></mrow></msup><mo>=</mo><mn>12</mn><mrow><mo>[</mo><msup><mrow>'+SR+'<mfrac><mover accent="true"><mi>a</mi><mo>¨</mo></mover><mi>a</mi></mfrac>'+SRC+'</mrow><mn>2</mn></msup><mo>+</mo><msup><mrow>'+SR+'<mfrac><msup><mover accent="true"><mi>a</mi><mo>˙</mo></mover><mn>2</mn></msup><msup><mi>a</mi><mn>2</mn></msup></mfrac><mo>+</mo><mfrac><mn>1</mn><mrow><msup><mi>a</mi><mn>2</mn></msup><msubsup><mi>R</mi><mi>c</mi><mn>2</mn></msubsup></mrow></mfrac>'+SRC+'</mrow><mn>2</mn></msup><mo>]</mo></mrow>',
 '<mover accent="true"><mi>R</mi><mo>˙</mo></mover><msup><mrow>'+R+'<mi>t</mi><mo>,</mo><mi>r</mi>'+RC+'</mrow><mn>2</mn></msup><mo>=</mo><mfrac><mrow><mn>2</mn><mi>G</mi><mi>M</mi>'+R+'<mi>r</mi>'+RC+'</mrow><mrow><mi>R</mi>'+R+'<mi>t</mi><mo>,</mo><mi>r</mi>'+RC+'</mrow></mfrac><mo>+</mo><mn>2</mn><mi>E</mi>'+R+'<mi>r</mi>'+RC,
 '<mi>L</mi>'+R+'<mi>t</mi>'+RC+'<mo>=</mo><mi>a</mi>'+R+'<mi>t</mi>'+RC+'<msubsup><mo largeop="true">∫</mo><mi>t</mi><mi mathvariant="normal">∞</mi></msubsup><mfrac><mrow><mi>c</mi><mspace width="0.17em"/><mi>d</mi><msup><mi>t</mi><mo>′</mo></msup></mrow><mrow><mi>a</mi>'+R+'<msup><mi>t</mi><mo>′</mo></msup>'+RC+'</mrow></mfrac>',
 '<mi>d</mi><msup><mi>s</mi><mn>2</mn></msup><mo>=</mo><mo>−</mo><mrow>'+SR+'<mn>1</mn><mo>−</mo><mfrac><msup><mi>r</mi><mn>2</mn></msup><msup><mi>L</mi><mn>2</mn></msup></mfrac>'+SRC+'</mrow><msup><mi>c</mi><mn>2</mn></msup><mi>d</mi><msup><mi>t</mi><mn>2</mn></msup><mo>+</mo><mfrac><mrow><mi>d</mi><msup><mi>r</mi><mn>2</mn></msup></mrow><mrow><mn>1</mn><mo>−</mo><msup><mi>r</mi><mn>2</mn></msup><mo>/</mo><msup><mi>L</mi><mn>2</mn></msup></mrow></mfrac><mo>+</mo><msup><mi>r</mi><mn>2</mn></msup><mi>d</mi><msup><mi mathvariant="normal">Ω</mi><mn>2</mn></msup><mo>,</mo><mspace width="2em"/><mi mathvariant="normal">Λ</mi><mo>=</mo><mfrac><mn>3</mn><msup><mi>L</mi><mn>2</mn></msup></mfrac>',
 '<mfrac><mrow><mn>4</mn><mi>π</mi></mrow><mn>3</mn></mfrac><msup><mi>L</mi><mn>3</mn></msup><mi>ρ</mi><msup><mi>c</mi><mn>2</mn></msup><mo>≤</mo><mfrac><mrow><msup><mi>c</mi><mn>4</mn></msup><mi>L</mi></mrow><mrow><mn>2</mn><mi>G</mi></mrow></mfrac><mspace width="1.5em"/><mo>⟹</mo><mspace width="1.5em"/><msub><mi>ρ</mi><mi>b</mi></msub><mo>=</mo><mfrac><mrow><mn>3</mn><msup><mi>β</mi><mn>2</mn></msup><msup><mi>c</mi><mn>2</mn></msup></mrow><mrow><mn>8</mn><mi>π</mi><mi>G</mi><msup><mi>L</mi><mn>2</mn></msup></mrow></mfrac><mo>,</mo><mspace width="1em"/><mi>β</mi><mo>≤</mo><mn>1</mn>',
 '<msub><mi>S</mi><mtext>GHY</mtext></msub><mo>=</mo><mfrac><mn>1</mn><mrow><mn>8</mn><mi>π</mi><mi>G</mi></mrow></mfrac><msub><mo largeop="true">∮</mo><mrow><mi mathvariant="normal">∂</mi><mi mathvariant="normal">ℳ</mi></mrow></msub><mi>K</mi><msqrt><mrow><mo>|</mo><mi>h</mi><mo>|</mo></mrow></msqrt><mspace width="0.17em"/><msup><mi>d</mi><mn>3</mn></msup><mi>x</mi>',
 '<msub><mi>ρ</mi><mi>b</mi></msub><mo>=</mo><mi>C</mi><mspace width="0.17em"/><msup><mi>L</mi><mrow>'+D+'<mo>−</mo><mn>2</mn></mrow></msup><mo>,</mo><mspace width="2em"/><msub><mi>S</mi><mi>b</mi></msub><mo>∝</mo><msup><mi>A</mi><mrow><mn>1</mn><mo>+</mo>'+D+'<mo>/</mo><mn>2</mn></mrow></msup><mo>,</mo><mspace width="2em"/><mi>L</mi>'+R+'<mi>t</mi>'+RC+'<mo>=</mo><mi>a</mi>'+R+'<mi>t</mi>'+RC+'<msubsup><mo largeop="true">∫</mo><mi>t</mi><msub><mi>t</mi><mtext>end</mtext></msub></msubsup><mfrac><mrow><mi>c</mi><mspace width="0.17em"/><mi>d</mi><msup><mi>t</mi><mo>′</mo></msup></mrow><mrow><mi>a</mi>'+R+'<msup><mi>t</mi><mo>′</mo></msup>'+RC+'</mrow></mfrac>',
 '<mn>1</mn><mo>+</mo><msub><mi>w</mi><mi>b</mi></msub><mo>=</mo><mo>−</mo><mfrac><mrow>'+D+'<mo>−</mo><mn>2</mn></mrow><mn>3</mn></mfrac><mrow>'+SR+'<mn>1</mn><mo>−</mo><mfrac><mi>c</mi><mrow><mi>H</mi><mi>L</mi></mrow></mfrac>'+SRC+'</mrow>',
 D+'<mo>=</mo><msub><mi>d</mi><mi>H</mi></msub><mo>−</mo><mn>2</mn><mo>,</mo><mspace width="2em"/><msub><mi>d</mi><mi>H</mi></msub>'+R+'<mi>c</mi>'+RC+'<mo>=</mo><mn>2</mn><mspace width="0.17em"/><mfrac><mrow><msqrt><mrow><mn>25</mn><mo>−</mo><mi>c</mi></mrow></msqrt><mo>+</mo><msqrt><mrow><mn>49</mn><mo>−</mo><mi>c</mi></mrow></msqrt></mrow><mrow><msqrt><mrow><mn>25</mn><mo>−</mo><mi>c</mi></mrow></msqrt><mo>+</mo><msqrt><mrow><mn>1</mn><mo>−</mo><mi>c</mi></mrow></msqrt></mrow></mfrac>',
]
FRIED = ('<msup><mi>H</mi><mn>2</mn></msup><mo>=</mo><mfrac><mrow><mn>8</mn><mi>π</mi><mi>G</mi></mrow><mn>3</mn></mfrac><mrow>'+SR+'<msub><mi>ρ</mi><mi>r</mi></msub><mo>+</mo><msub><mi>ρ</mi><mi>m</mi></msub><mo>+</mo><msub><mi>ρ</mi><mi>b</mi></msub>'+SRC+'</mrow><mo>,</mo><mspace width="2em"/><mfrac><mrow><mi>d</mi><mi>L</mi></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac><mo>=</mo><mi>H</mi><mi>L</mi><mo>−</mo><mi>c</mi>')
EQ = EQ[:4] + EQ[5:8] + [FRIED] + EQ[8:]
IMGS = ['fig_spacetime.png', 'fig_wz.png']
FIGS = [('fig1.png', 'Δχ² against ΛCDM as a function of the boundary exponent Δ, with DES-Dovekie supernovae.'),
        ('fig2.png', 'The equation of state w in four redshift bins (a binned reconstruction), against the boundary\'s curve for Δ = 2√2.')]
GREEK = 'A-Za-z0-9Α-Ωα-ω'


def inl(t):
    t = t.replace('\\[', '\x01').replace('\\]', '\x02')
    links = []
    def keep(m):
        links.append((m.group(1), m.group(2))); return f'\x03{len(links) - 1}\x03'
    t = re.sub(r'\[([^\]]+)\]\(([^)\s]+)\)', keep, t)
    t = html.escape(t, quote=False)
    t = re.sub(r'\\(.)', r'\1', t)
    t = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', t)
    t = re.sub(r'\^\(([^)]*)\)', r'<sup>\1</sup>', t)
    t = re.sub(r'\^([A-Za-z])_([A-Za-z])', r'<sup>\1<sub>\2</sub></sup>', t)
    t = re.sub(r'\^(\d+(?:\.\d+)?)', r'<sup>\1</sup>', t)
    t = re.sub(rf'(?<=[{GREEK}ℓ₀-₉])_([{GREEK}]+)', r'<sub>\1</sub>', t)
    t = t.replace('\x01', '[').replace('\x02', ']')
    t = re.sub('\x03(\\d+)\x03', lambda m: f'<a href="{html.escape(links[int(m.group(1))][1])}">{inl(links[int(m.group(1))][0])}</a>', t)
    return t


md = md.replace('(figure below)', '(Figure 3)')
lines = md.split('\n')
out, i, eqn, fign, imgn, embn = [], 0, 0, 0, 0, 0
para = []


def flush():
    global para
    if para:
        out.append('<p>' + inl(' '.join(para)) + '</p>'); para = []


while i < len(lines):
    l = lines[i]
    if l.startswith('```'):
        flush(); j = i + 1
        while not lines[j].startswith('```'):
            j += 1
        out.append(f'<div class="eq"><math display="block">{EQ[eqn]}</math><span class="eqno">({eqn + 1})</span></div>')
        eqn += 1; i = j + 1; continue
    if l.startswith('# '):
        flush(); out.append(f'<h1>{inl(l[2:])}</h1>'); i += 1; continue
    if l.startswith('@'):
        flush(); j = i + 1
        while j < len(lines) and not lines[j].strip():
            j += 1
        aff = ''
        if j < len(lines) and lines[j].strip() == 'Independent researcher':
            aff = '<div class="affil">Independent researcher</div>'; i = j
        out.append('<div class="byline"><div class="author">Eli Afram</div>' + aff + '<div class="meta">Preprint · 11 December 2026</div></div>'); i += 1; continue
    if l.startswith('&#91;image:'):
        flush(); cap = html.unescape(l)[len('[image:'):].strip()
        cap = cap[:-2] if cap.endswith('\\]') else cap.rstrip(']')
        f = IMGS[imgn]; imgn += 1; fign += 1
        out.append(f'<figure><img src="{f}"/><figcaption><strong>Figure {fign}.</strong> {inl(cap)}.</figcaption></figure>')
        i += 1; continue
    if l.startswith('## '):
        flush(); h = l[3:]
        if h.startswith('1. Introduction'):
            out.append('<p class="keywords"><strong>Keywords:</strong> dark energy; holographic dark energy; future event horizon; future singularities; sudden singularity; phantom crossing; DESI</p></div>')
        if h == 'Abstract':
            out.append('<div class="abstract"><h2 class="abs">Abstract</h2>'); i += 1; continue
        cls = ' class="refs"' if h == 'References' else ''
        out.append(f'<h2{cls}>{inl(h)}</h2>'); i += 1; continue
    if l.startswith('### '):
        flush(); out.append(f'<h3>{inl(l[4:])}</h3>'); i += 1; continue
    if l.startswith('&#91;embedded content:'):
        flush(); cap = html.unescape(l)[len('[embedded content:'):].strip()
        cap = cap[:-2] if cap.endswith('\\]') else cap
        f, lead = FIGS[embn]; embn += 1; fign += 1
        out.append(f'<figure><img src="{f}"/><figcaption><strong>Figure {fign}.</strong> {inl(lead)} {inl(cap)}.</figcaption></figure>')
        i += 1; continue
    if l.startswith('|'):
        flush(); rows = []
        while i < len(lines) and lines[i].startswith('|'):
            rows.append([c.strip() for c in lines[i].strip().strip('|').split('|')]); i += 1
        hdr, body = rows[0], [r for r in rows[2:]]
        tb = '<table><thead><tr>' + ''.join(f'<th>{inl(c)}</th>' for c in hdr) + '</tr></thead><tbody>'
        tb += ''.join('<tr>' + ''.join(f'<td>{inl(c)}</td>' for c in r) + '</tr>' for r in body) + '</tbody></table>'
        out.append(tb); continue
    m = re.match(r'^(\d+)\. (.*)', l)
    if m or l.startswith('- '):
        flush(); ordered = bool(m); items = []
        while i < len(lines) and (re.match(r'^\d+\. ', lines[i]) if ordered else lines[i].startswith('- ')):
            items.append(re.sub(r'^(\d+\. |- )', '', lines[i])); i += 1
        tag = 'ol' if ordered else 'ul'
        start = f' start="{m.group(1)}"' if ordered and m.group(1) != '1' else ''
        out.append(f'<{tag}{start}>' + ''.join(f'<li>{inl(x)}</li>' for x in items) + f'</{tag}>'); continue
    if not l.strip():
        flush(); i += 1; continue
    para.append(l.strip()); i += 1
flush()
assert eqn == len(EQ), (eqn, len(EQ))
assert fign == 4 and imgn == len(IMGS), (fign, imgn)
CSS = open('paper.css', encoding='utf-8').read()
doc = f'<!DOCTYPE html><html lang="en-AU"><head><meta charset="utf-8"><title>The Cosmic Boundary Singularity Hypothesis: Dark Energy from the Light Cone of a Future Singularity</title><style>{CSS}</style></head><body>' + '\n'.join(out) + '</body></html>'
open(OUT, 'w', encoding='utf-8').write(doc)
print('equations', eqn, 'figures', fign, 'blocks', len(out))
