"""Render the manuscript and four accessible vector figures. Python-Markdown required."""
from pathlib import Path
from html import escape
import markdown,json
root=Path(__file__).resolve().parents[1]
out=root/'manuscript'
data=json.loads((root/'results/recount.json').read_text())
ink='#142f43';teal='#006e70';red='#a5462c'; muted='#425e6d'
def txt(x,y,s,size=14,color=ink,anchor='start',bold=400):
    return f'<text x="{x}" y="{y}" font-family="Arial,sans-serif" font-size="{size}" font-weight="{bold}" fill="{color}" text-anchor="{anchor}">{escape(str(s))}</text>'
def line(x,y,x2,y2,c='#cdd9db',w=1):
    return f'<line x1="{x}" y1="{y}" x2="{x2}" y2="{y2}" stroke="{c}" stroke-width="{w}"/>'
fig={}
def save(i,title,svg,h):
    fig[i]=f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 660 {h}" role="img" aria-label="{escape(title)}"><title>{escape(title)}</title>{svg}</svg>'
    (root/f'figures/Figure{i}.svg').write_text(fig[i])
def bars(i,title,rows,x0,x1,mx,tick,dy):
    yy=45+len(rows)*dy
    a=txt(0,18,title,14,muted,'start',700)
    for t in range(0,mx+1,tick):
        x=x0+(x1-x0)*t/mx
        a+=line(x,30,x,yy)+txt(x,yy+18,str(t)+'%',12,muted,'middle')
    for j,(label,value,note) in enumerate(rows):
        y=37+(j+.5)*dy
        col=teal if j==i%3 else '#3b586e'
        a+=txt(0,y+5,label,14)+f'<rect x="{x0}" y="{y-8}" width="{value*(x1-x0)/mx}" height="16" fill="{col}"/>'
        a+=txt(656,y+5,note,14,ink,'end',700)
    save(i,title,a,yy+28)
h=data['B']['high']['all']
bars(1,'External reference coverage   /   high and very high confidence',[(s,100*h[k]/362,f"{h[k]} / 362    {h[k]/362:.2%}") for k,s in [('raw','Raw first'),('external','External first'),('top2','Raw first two')]],131,480,50,10,38)
def forest(i,title,rows,lo,hi,ticks):
    def x(z):return 172+306*(z-lo)/(hi-lo)
    yend=36+len(rows)*39
    a=txt(0,18,title,14,muted,'start',700)
    for t in ticks:a+=line(x(t),29,x(t),yend,'#78929b' if t==0 else '#d3dcdf',1.3)+txt(x(t),yend+17,str(t),12,muted,'middle')
    for j,(name,d,(l,u)) in enumerate(rows):
        y=52+39*j;c=red if d<0 else teal
        a+=txt(0,y+5,name,14)+line(x(l),y,x(u),y,c,2.4)+line(x(l),y-5,x(l),y+5,c,2)+line(x(u),y-5,x(u),y+5,c,2)
        a+=f'<circle cx="{x(d)}" cy="{y}" r="5.5" fill="{c}"/>'
        a+=txt(655,y+5,f'{d:.2f}  [{l:.2f}, {u:.2f}]',13,ink,'end',700)
    save(i,title,a,yend+25)
rr=[]
for k,s in [('high','High / very high'),('other','Other tiers'),('all','All tiers')]:
    v=data['area'][k];(a,b),(c,d)=v['counts']
    rr.append((s,100*(a/b-c/d),v['difference_ci_pp']))
forest(2,'Self first   /   outside minus inside catalytic domains (percentage points)',rr,-40,40,[-40,-20,0,20,40])
rows=[('Activation segment',627,23.89),('Kinase domain, other',824,6.89),('Kinase domain, unresolved',305,8.20),('Other annotated domains',770,4.65),('Unannotated regions',7503,0.71),('Non-kinase substrates',201859,0.43)]

bars(3,'Family member in top ten   /   regional mean and site count',[(s,v,f'{v:.2f}%    n = {n:,}') for s,n,v in rows],198,488,25,5,31)
v=data['co']
forest(4,'At least one additional family member   /   percent of BCKDK top-ten sites',[(n,100*a/b,z) for n,(a,b),z in zip(('Activation segment','Remaining sites'),v['counts'],v['group_ci_pct'])],0,100,[0,25,50,75,100])
s=(out/'CDL006_v2.3.md').read_text()
pages=s.strip().split('\n---\n')
css=(root/'scripts/paper.css').read_text()
html='<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CDL-006 v2.3 | Kinase self-assignment and context-dependent PDHK-family ranking in AlphaFold Kinome</title><style>'+css+'</style><body>'
sections=['Abstract','Methods','External coverage','Confidence strata','Common panel','Annotation classes','Regional ranks','Co-ranking','Secondary analyses','Inference','Discussion','Research record']
assert len(pages)==len(sections)
for j,pg in enumerate(pages):
    body=markdown.markdown(pg,extensions=['tables'])
    for k,v in fig.items():body=body.replace('<p>{{figure'+str(k)+'}}</p>','<figure>'+v+'</figure>')
    html+=f'<section><header>CDL-006 &nbsp; / &nbsp; v2.3 <b>{sections[j].upper()}</b></header><main>{body}</main><footer>Hsieh &nbsp; · &nbsp; AlphaFold Kinome ranking audit <b>{j+1:02d} &nbsp; / &nbsp; {len(pages)}</b></footer></section>'
(out/'CDL006_v2.3.html').write_text(html+'</body></html>')
