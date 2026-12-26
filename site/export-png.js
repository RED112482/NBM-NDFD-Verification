/* Browser-native export of the verification map + entire graph/ranking panel.
 * This uses existing rendered NOAA canvases without changing any source data.
 * Loaded after the main viewer script to share its state and color palettes.
 */
'use strict';
async function exportVerificationPNG(){
 const btn=document.getElementById('exportPngBtn');
 const map=document.getElementById('mapCanvas');
 const chart=document.getElementById('graphCanvas');
 if(!map.width||!chart.width){alert('Map and graph are still loading.');return}
 btn.disabled=true;
 const old=btn.textContent;btn.textContent='Rendering PNG…';
 try{
  if(document.fonts&&document.fonts.ready)await document.fonts.ready;
  const W=2100,H=1140,P=24,G=20,T=157;
  const pw=(W-2*P-G)/2,ph=H-T-P,rx=P+pw+G,plotY=T+107,plotH=665;
  const canvas=document.createElement('canvas');
  canvas.width=W;canvas.height=H;
  const g=canvas.getContext('2d',{alpha:false});
  if(!g)throw new Error('Canvas export unavailable');
  function fill(color,x,y,w,h){g.fillStyle=color;g.fillRect(x,y,w,h)}
  function label(value,x,y,size=15,color='#edf8ff',bold=false){
   g.font=(bold?'700 ':'500 ')+size+'px Poppins,Arial,sans-serif';
   g.fillStyle=color;g.fillText(String(value??''),x,y);
  }
  function wrapped(value,x,y,width,size=13,maxLines=3,color='#bbd3e2',lh=19){
   g.font='500 '+size+'px Poppins,Arial,sans-serif';
   let line='',written=0;
   for(const word of String(value??'').split(/\s+/)){
    const next=line?line+' '+word:word;
    if(line&&g.measureText(next).width>width){
     label(line,x,y,size,color);y+=lh;written++;
     if(written>=maxLines)return y;
     line=word;
    }else line=next;
   }
   if(line){label(line,x,y,size,color);y+=lh}
   return y;
  }
  function panel(x,y,w,h){
   fill('#102237',x,y,w,h);
   g.strokeStyle='#345875';g.lineWidth=2;g.strokeRect(x,y,w,h);
  }
  function image(source,x,y,w,h){
   fill('#071723',x,y,w,h);
   const scale=Math.min(w/source.width,h/source.height);
   const dw=source.width*scale,dh=source.height*scale;
   g.drawImage(source,x+(w-dw)/2,y+(h-dh)/2,dw,dh);
  }
  const product=S.product==='mint'?'MinT':S.product==='maxt'?'MaxT':'PoP12';
  const reference=S.product==='pop'?'URMA QPE':S.analysisSource==='analysis'?'URMA':'RTMA';
  const valid=S.date?UTC(S.date):'Unavailable';
  const day=forecastDayLabel(S.date);
  const mapMode=S.mapmode==='analysis'?'Analysis only':
   S.mapmode==='error'?(S.product==='pop'?'Brier score vs URMA':'Forecast − Analysis'):'Forecast';
  fill('#07131e',0,0,W,H);
  panel(P,P,W-2*P,T-P-10);
  label('NBM/NDFD VERIFICATION EXPLORER',P+18,62,31,'#f1fbff',true);
  label('WFO Mobile/Pensacola · Archived NOAA forecast verification',P+18,92,16,'#acd4e5');
  label('DAY: '+day+'     ELEMENT: '+product+'     FORECAST GUIDANCE: '+sourceName(),
   P+18,122,19,'#d2f4ff',true);
  label('ANALYSIS REFERENCE: '+reference+'    VALID: '+valid+
    '    LEAD: −'+S.lead+'h    AREA: '+S.scope.toUpperCase(),P+18,146,15,'#b9deef');
  panel(P,T,pw,ph);panel(rx,T,pw,ph);
  label(document.getElementById('mapTitle').textContent,P+16,T+30,20,'#edfaff',true);
  wrapped(document.getElementById('mapMeta').textContent,P+16,T+54,pw-32,12,2,'#a8cce0',18);
  label(document.getElementById('graphTitle').textContent,rx+16,T+30,20,'#edfaff',true);
  label((S.chartmode==='lead'?'Single date · multiple leads':'Multiple dates · fixed lead')+
    '  ·  '+(S.product==='pop'?'Brier score':S.metric.toUpperCase()),
    rx+16,T+53,13,'#a8cce0');
  const iw=pw-32;
  image(map,P+16,plotY,iw,plotH);
  const rankW=235,graphW=iw-rankW-12;
  image(chart,rx+16,plotY,graphW,plotH);
  const rankingX=rx+16+graphW+12;
  panel(rankingX,plotY,rankW,plotH);
  let y=wrapped(document.getElementById('rankingTitle').textContent,
    rankingX+10,plotY+24,rankW-20,14,2,'#c8eeff',18)+6;
  const rankEl=document.getElementById('rankings');
  const items=Array.from(rankEl.querySelectorAll('.rank-item'));
  const slot=Math.min(78,Math.max(49,(plotY+plotH-y-105)/Math.max(1,items.length)));
  for(const el of items){
   const x=rankingX+8,h=slot-5,w=rankW-16;
   const color=getComputedStyle(el).borderTopColor||'#579abb';
   fill(el.dataset.guidance===S.lockedGuidance?'#28445f':'#142e43',x,y,w,h);
   g.strokeStyle=color;g.lineWidth=2;g.strokeRect(x,y,w,h);
   label(el.querySelector('strong')?.textContent,x+7,y+19,16,color,true);
   label(el.querySelector('span')?.textContent,x+51,y+19,12,'#f3fbff',true);
   wrapped(el.querySelector('div')?.textContent,x+7,y+38,w-14,11,h>63?2:1,'#bbd7e5',14);
   y+=slot;
  }
  if(items.length===0)wrapped(rankEl.textContent,rankingX+10,y+8,rankW-20,13,5);
  wrapped(document.getElementById('rankWarning').textContent,rankingX+10,
    Math.min(plotY+plotH-70,y+6),rankW-20,10,4,'#a2c1d1',14);
  const error=S.mapmode==='error';
  const lo=S.product==='pop'?0:error?-12:20;
  const hi=S.product==='pop'?(error?1:100):(error?12:110);
  const barY=plotY+plotH+47;
  label(document.getElementById('scaleTitle').textContent,P+16,barY-16,15,'#ecfaff',true);
  for(let i=0;i<iw;i++){
   fill(colors(lo+(hi-lo)*i/(iw-1),error),P+16+i,barY,1,16);
  }
  const n=S.product==='pop'?10:error?6:9;
  for(let i=0;i<=n;i++){
   const v=lo+(hi-lo)*i/n;
   label(S.product==='pop'&&error?v.toFixed(1):Math.round(v),
    P+16+Math.max(0,Math.min(iw-32,iw*i/n-11)),barY+36,12,'#d2e7f0');
  }
  wrapped(document.getElementById('scaleCaption').textContent,P+16,barY+61,iw,12,2,'#b2cddd',18);
  wrapped(document.getElementById('graphHint').textContent,rx+16,barY-17,iw,13,2,'#d6edf8',20);
  wrapped(S.product==='pop'?'Brier vs URMA 12h QPE · Lower is better':
   'White dashed: operational analysis · Cyan dashed: optional QMD native 18h',
   rx+16,barY+48,iw,13,2,'#a8cfdf',19);
  label('Map: '+mapMode+' · Highlight: '+srcTitle(focusedGuidance()),
    rx+16,barY+110,13,'#ddf2ff',true);
  label('NOAA source data unchanged',P+16,H-30,12,'#80a8ba');
  label('Exported '+new Date().toISOString().slice(0,16).replace('T',' ')+'Z',
    W-300,H-30,12,'#80a8ba');
  const blob=await new Promise((resolve,reject)=>{
   canvas.toBlob(b=>b?resolve(b):reject(new Error('PNG encoding failed')),'image/png');
  });
  const url=URL.createObjectURL(blob),a=document.createElement('a');
  const clean=v=>String(v).replace(/[^A-Za-z0-9-]+/g,'-');
  a.download='MOB_'+clean(product)+'_'+clean(forecastDayKey(S.date)||'unknown')+
   '_'+clean(sourceName())+'_'+clean(reference)+'_'+S.lead+'h.png';
  a.href=url;document.body.appendChild(a);a.click();a.remove();
  setTimeout(()=>URL.revokeObjectURL(url),30000);
 }catch(e){
  console.error('Export PNG failed:',e);
  alert('PNG export failed: '+e.message);
 }finally{
  btn.disabled=false;btn.textContent=old;
 }
}
document.getElementById('exportPngBtn').addEventListener('click',exportVerificationPNG);
