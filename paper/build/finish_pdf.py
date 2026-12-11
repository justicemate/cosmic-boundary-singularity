import pymupdf as fitz
doc = fitz.open('raw.pdf')
n = doc.page_count
for i, p in enumerate(doc):
    w, h = p.rect.width, p.rect.height
    p.insert_text(fitz.Point(w / 2 - 6, h - 28), f'{i + 1}', fontname='tiro', fontsize=9, color=(0.35, 0.35, 0.35))
    if i > 0:
        p.insert_text(fitz.Point(59.5, 40), 'E. Afram  ·  The Cosmic Boundary Singularity Hypothesis', fontname='tiro', fontsize=8, color=(0.45, 0.45, 0.45))
        p.draw_line(fitz.Point(59.5, 45), fitz.Point(w - 59.5, 45), color=(0.75, 0.75, 0.75), width=0.4)
doc.set_metadata({'title': 'The Cosmic Boundary Singularity Hypothesis: Dark Energy from the Light Cone of a Future Singularity', 'author': 'Eli Afram',
                  'subject': 'Preprint: dark energy as the energy of the light cone of a future singularity, tested against DESI DR2, CMB and supernova data',
                  'keywords': 'dark energy; holographic dark energy; future event horizon; future singularities; sudden singularity; phantom crossing; DESI',
                  'creator': '', 'producer': ''})
doc.save('Afram_2026_Cosmic_Boundary_Singularity_Hypothesis.pdf', garbage=3, deflate=True)
print('pages', n)
