"""Dependency-free SVG rendering for the paired controls."""
def draw(here,runs):
    ink='#142e44'
    grey='#4b6475'
    teal='#007c72'
    orange='#bc4b19'
    a=['<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="630" viewBox="0 0 1020 630">',
       '<rect width="100%" height="100%" fill="#f8fafb"/>','<g font-family="Arial,sans-serif">']
    def text(x,y,s,size=16,color=ink,bold=400,anchor='start'):
        a.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{bold}" text-anchor="{anchor}">{s}</text>')
    def line(x,y,u,v,c='#d7e1e5',w=1):
        a.append(f'<path d="M{x} {y} L{u} {v}" stroke="{c}" stroke-width="{w}"/>')
    text(45,43,'MODEL 16     /     FACTORIAL CONTROLS',15,teal,700)
    text(45,88,'How does vessel movement change tumour growth?',32,ink,700)
    text(45,123,'Tumour mass at t = 300 relative to the blocked case, with all other model settings held fixed.',18,grey)
    for x,c,s in [(46,orange,'Vessel growth off'),(295,teal,'Vessel growth on')]:
        line(x,170,x+32,170,c,10)
        text(x+45,176,s,17,c,700)
    base=runs['000']['mass'][-1]
    scale=610/max(14,max(r['mass'][-1]/base for r in runs.values()))
    for v in range(0,int(610/scale)+1,2):
        x=282+scale*v
        line(x,215,x,529)
        text(x,554,str(v)+'×',14,grey,400,'middle')
    for i,s in enumerate(['No movement','Chemotaxis only','Diffusion only','Both']):
        y=253+79*i
        text(46,y+6,s,18,ink,600)
        for j,c in enumerate([orange,teal]):
            v=runs[f'{i:02b}{j}']['mass'][-1]/base
            z=y+12*(2*j-1)
            line(282,z,282+scale*v,z,c,15)
            text(292+scale*v,z+5,f'{v:.2f}×',15,c,700)
    text(46,601,'One deterministic simulation per setting. Movement refers to new vessels. All cases retain the parent vessel.',16,grey)
    (here/'controls.svg').write_text('\n'.join(a+['</g></svg>']),encoding='utf8')

