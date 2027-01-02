"""Plot measured diagnostic residuals, retaining the rejected startup points."""
from pathlib import Path
import csv,numpy as np
from html import escape

def chart():
    with open('motion35.csv') as stream:data=list(csv.DictReader(stream))
    out=['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="540" viewBox="0 0 1080 540" role="img" aria-labelledby="title desc">',
         '<title id="title">Momentum balance during startup</title>',
         '<desc id="desc">Two matched comparisons of port aileron and rudder for eight time steps. The red dashed line is the five percent acceptance limit.</desc>',
         '<rect width="1080" height="540" fill="#f8fafc"/>',
         '<g font-family="Inter, Segoe UI, Arial, sans-serif" fill="#172f46">']
    def label(x,y,text,size=16,weight=400,color='#18314a',anchor='start'):
        out.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{escape(text)}</text>')
    def line(x,y,x2,y2,color='#d4dfe7',w=1,dash=''):
        out.append(f'<path d="M{x} {y} L{x2} {y2}" stroke="{color}" stroke-width="{w}" stroke-dasharray="{dash or "none"}"/>')
    label(36,43,'Momentum balance at startup',29,700)
    label(36,73,'Integrated momentum residual as a fraction of summed term magnitudes  ·  40 µs per update',17,400,'#536b80')
    treatments=[('flow','#364b68','Baseline'),('corrected','#b45f12','Two corrections'),('extra','#008276','Five corrections')]
    for x,(k,col,name) in zip([61,247,485],treatments):
        line(x,109,x+33,109,col,3);label(x+42,114,name)
    line(744,109,777,109,'#c7314a',2,'5 4');label(786,114,'5% acceptance limit')
    for x0,kind,title in [(72,'port','Port aileron'),(598,'rudder','Rudder')]:
        y=lambda value:445-value*5.7
        label(x0,159,title,20,700)
        for tick in [0,10,20,30,40,45]:
            if tick!=45:label(x0-12,y(tick)+5,str(tick)+'%',14,400,'#536b80','end')
            line(x0,y(tick),x0+408,y(tick))
        line(x0,y(5),x0+408,y(5),'#c7314a',1.8,'5 4')
        x=lambda i:x0+408*i/7
        for i in range(8):label(x(i),468,str(i+1),14,400,'#536b80','middle')
        label(x0+204,492,'Update',15,500,'#536b80','middle')
        for k,col,name in treatments:
            chosen=[r for r in data if r['case']==f'{kind}-{k}-1'][:8]
            assert len(chosen)==8 and all(abs(float(r['dt'])-4.e-5)<1.e-12 for r in chosen)
            vals=[float(r['momDefect'])/float(r['momScale'])*100 for r in chosen]
            assert max(vals)<45
            pts=' '.join(f'{x(i):.2f},{y(v):.2f}' for i,v in enumerate(vals))
            out.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2.7" stroke-linejoin="round"/>')
            for i,v in enumerate(vals):out.append(f'<circle cx="{x(i):.2f}" cy="{y(v):.2f}" r="4" fill="{col}"><title>{escape(name)}, update {i+1}, {v:.3f}%</title></circle>')
    label(36,525,'Flusim Adaptive35   /   Local water tests at 1.5 m/s   /   All three settings use two pressure correctors.',14,400,'#536b80')
    out.append('</g></svg>')
    Path('startup35.svg').write_text('\n'.join(out)+'\n',encoding='utf-8')
if __name__=='__main__':chart()
