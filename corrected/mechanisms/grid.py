"""Quantify the archived early grid comparison. All differences use dx=1 as reference."""
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
r=np.genfromtxt(here.parent/'results'/'switch_model16_grid_check.csv',names=True,delimiter=',')
t=r['t']
gap=100*(r['mass_dx05']/r['mass_dx1']-1)
peak=np.argmax(abs(gap))
print('peak time, percent, last percent',t[peak],gap[peak],gap[-1])
for field in ('edge','front'):
    a,b=r[field+'_dx1'],r[field+'_dx05']
    assert np.nanmax(abs(a-b))==1.5
    print(field,np.nanmax(abs(a-b)), 'one missing', t[np.isnan(a)!=np.isnan(b)])
assert t[peak]==56 and abs(gap[peak]-3.515)<.002
ink='#142e44'
a=['<svg xmlns="http://www.w3.org/2000/svg" width="1020" height="460" viewBox="0 0 1020 460">',
   '<rect width="100%" height="100%" fill="#f8fafb"/>','<g font-family="Arial,sans-serif" fill="#142e44">']
def text(x,y,msg,size=17,weight=400):
    a.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}">{msg}</text>')
text(44,55,'How much did a finer grid change tumour mass?',31,700)
text(44,91,'Active case only   /   Percentage difference from the original grid when spacing falls from 1 to 0.5')
for v in range(5):
    y=370-v*55
    a.append(f'<path d="M95 {y}H880" stroke="#d7e1e5"/>')
    text(50,y+5,f'{v}%')
for v in range(0,61,10):
    text(90+13*v,398,v)
points=' '.join(f'{95+13*x},{370-55*y}' for x,y in zip(t,gap))
a.append(f'<polyline fill="none" stroke="#007c72" stroke-width="4" points="{points}"/>')
for i in (peak,-1):
    x,y=95+13*t[i],370-55*gap[i]
    a.append(f'<circle cx="{x}" cy="{y}" r="6" fill="#bc4b19"/>')
    text(x-80 if i==peak else x+15,y-20 if i==peak else y+5,f'{gap[i]:.2f}%',18,700)
text(96,438,'Model time   /   The comparison ends at 60. The headline mass ratio uses time 300.',17,600)
(here/'grid.svg').write_text('\n'.join(a+['</g></svg>']),encoding='utf8')

