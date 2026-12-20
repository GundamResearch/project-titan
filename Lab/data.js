const el=id=>document.getElementById(id), signed=n=>(n>0?'+':'')+n, color=n=>n>0?'var(--rust)':'var(--green)'
el('layer').onclick=()=>{let a=el('animal'),skin=a.src.endsWith('profile.webp');a.src=skin?'attachments.webp':'profile.webp';a.alt=skin?'Illustrative muscle and bone attachment proxies':'Illustrative reconstruction in profile';el('layer').textContent=skin?'Show exterior':'Reveal anatomy'}
async function csv(name){
 const response=await fetch(name+'.csv');if(!response.ok)throw Error(name)
 const [header,...rows]=(await response.text()).trim().split(/\r?\n/).map(s=>s.split(','))
 return rows.map(r=>Object.fromEntries(header.map((k,i)=>[k,isNaN(+r[i])?r[i]:+r[i]])))
}
csv('walking').then(rows=>{
 function draw(){
 let equal=el('mass').selectedIndex,key=equal?'equal_total_J':'original_total_J',a=rows.slice().sort((u,v)=>u[key]-v[key]),med=a[23][key]
 el('median').textContent=signed((med/1000).toFixed(3))+' kJ median';el('median').style.color=color(med)
 el('bars').replaceChildren(...a.map((r,i)=>{
 let n=r[key],b=document.createElement('button'),h=Math.abs(n)/Math.max(2500,...rows.map(v=>Math.abs(v[key])))*48
 b.style.cssText='--color:'+color(n)+';--h:'+h+'%;--top:'+(n>0?50-h:50)+'%'
 b.title='Pair '+(rows.indexOf(r)+1)+' · '+r.pattern+' · '+signed((n/1000).toFixed(3))+' kJ'
 b.setAttribute('aria-label',b.title);b.onfocus=b.onclick=b.onmouseenter=()=>el('walk').textContent=b.title
 if(i===23)b.onclick();return b}))
 el('summary').textContent=equal?'At 6,914 kg each, the tall form required less work in every feasible pair.':'At 7,320 kg versus 6,914 kg, the tall form required more work in every feasible pair. Hindlimb costs outweighed trunk savings.'
 }
 el('mass').onchange=draw;draw()
}).catch(()=>el('walk').textContent='Could not load walking.csv. Reload to retry.')
csv('exchange').then(rows=>{
 let x=0,y=0
 const fmt=n=>+n.toFixed(3)
 function draw(){
 const [gap,load,fit,mesh]=[...document.querySelectorAll('#params select')].map(t=>t.value)
 const data=rows.filter(r=>r.spacing_pp==gap&&r.load_percent==load&&r.refit==fit&&r.mesh==mesh).sort((a,b)=>b.y_mm-a.y_mm||a.x_mm-b.x_mm)
 const r=data.find(r=>r.x_mm===x&&r.y_mm===y)
 el('xy').textContent='x = '+fmt(x)+' mm, y = '+fmt(y)+' mm'
 el('grid').replaceChildren(...data.map(t=>{
 const b=document.createElement('button');b.className=t.classification;b.textContent=t.classification==='reversal'?'◆':t.classification==='short_lower_both'?'+':'–'
 b.title='x '+fmt(t.x_mm)+' mm, y '+fmt(t.y_mm)+' mm · '+t.classification.replaceAll('_',' ');b.setAttribute('aria-label',b.title);b.setAttribute('aria-pressed',t===r)
 b.onclick=()=>{x=t.x_mm;y=t.y_mm;draw();el('grid').children[data.indexOf(t)].focus({preventScroll:true})};return b}))
 el('result').textContent=r.classification==='reversal'?'The ranking reverses.':r.classification==='short_lower_both'?'The short back stores less twice.':'The tall back stores less twice.'
 el('readout').innerHTML=['A','B'].map(k=>{
 let s=r['short_U_'+k+'_J'],t=r['tall_U_'+k+'_J'],d=100*(t/s-1)
 return '<div class="pair">S1 '+r['S1_'+k+'_pct']+'% &nbsp; / &nbsp; D1 '+r['D1_'+k+'_pct']+'%<strong style="color:'+color(d)+'">'+signed(d.toFixed(1))+'%</strong>Tall '+t.toFixed(4)+' J &nbsp; · &nbsp; Short '+s.toFixed(4)+' J</div>'}).join('')
 el('count').textContent=data.filter(t=>t.classification==='reversal').length+' of 49 offsets reverse the ranking at this setting.'
 }
 el('params').onchange=draw;el('down').onclick=()=>{x=0;y=-3;draw()};el('zero').onclick=()=>{x=y=0;draw()};draw()
}).catch(()=>el('result').textContent='Could not load exchange.csv. Reload to retry.')
