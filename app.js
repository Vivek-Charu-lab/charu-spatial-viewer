import {geneColorDialog} from './gene-color.js';
import {localCountSource} from './native-index.js';
import {composeMarkers,markerData,ramps,channels,smoothField} from './marker-view.js';
import {openCompanion,studyFingerprint} from './companion.js';
import {nativePointSource} from './native-points.js';
import {availableGeneMatrices,geneSource} from './reader.js';
import {readMolecules} from './expression.js';
import {Pane,extent,inside,contains,pointPicker,drawLabels,pointRaster,inkValue} from './plots.js';
import {drawDemoImage} from './demo.js';
const $=id=>document.getElementById(id), number=n=>n.toLocaleString(), palette=['#ba637b','#48988b','#e5a255','#8388be','#74a95f','#50a4c0','#bd80b1','#b89e53','#758fb6','#d77f62'];
const option=(key,label=key)=>new Option(label,key);
const replace=(el,items)=>el.replaceChildren(...items);
const notice=msg=>{ $('notice').hidden=!msg;$('notice').textContent=msg };
const report=e=>{openingStatus(null);notice(e?.message||String(e))};
const quiet=e=>{if(e?.message!=='Gene selection changed.')report(e)};
const studyInfo={'main_sp_slim.zarr':['MN kidney study','Slim export · cells, outlines, embeddings and expression'],'main_sp.zarr':['MN kidney study · full','Full export with tissue images']};
const displayName=name=>studyInfo[name]?.[0]||String(name).replace(/\.zarr$/i,'').replace(/[_-]+/g,' ');
function openingStatus(title,step){
  const on=title!==null;$('opening').hidden=!on;document.querySelector('.welcome-actions').hidden=on;
  if(on){if(title)$('openingTitle').textContent=title;$('openingStep').textContent=step||''}
}
// While the welcome screen is showing, progress belongs in its loading card, not the banner.
function stage(title,step){if(document.body.classList.contains('awaiting-study')){notice('');openingStatus(title,step)}else notice(step)}
const plotStatus=(id,text)=>{const el=$(id+'Status');el.hidden=!text;el.textContent=text||''};
let study,xy,annotation,regionMask,tissueXY,layer,image='',region='',lasso,mask,matched=0,finite=0,opening=0,colorJob=0,embJob=0,regionJob=0,filterJob=0;
let markerSet=[],markerFocus='',geneColors=Object.create(null);
// Tags are a viewer-side categorical column. It behaves like any metadata field under this key.
const TAG='__viewer_tags__';let tagColumn=null,tagLabels=null;
let regionCodes=null,overviewNow=false,totals=null,totalsField='',totalsJob=null;
const openGeneColor=geneColorDialog((name,value)=>{
  if(value)geneColors[name]=value;else delete geneColors[name];
  displayMarkers();
  [...$('markerList').querySelectorAll('.gene-color-button')].find(button=>button.dataset.gene===name)?.focus();
});
let nativeMatrices=[],expressionMatrix='',pendingMarkers=null,slimMatrix=false;
function matrixLabel(key){
  if(key==='companion')return 'Study companion';
  if(key==='layers/counts')return 'Raw counts · layers/counts';
  return slimMatrix?'DeSpotX · X':'Stored expression · X';
}
function matrixChoices(){
  const keys=companion?[...nativeMatrices,'companion']:nativeMatrices;
  replace($('expressionMatrix'),keys.map(k=>option(k,matrixLabel(k))));
  $('expressionMatrix').value=expressionMatrix;
  $('matrixControl').hidden=$('geneMode').value!=='cells'||!keys.length;
}
function defaultMatrix(){return companion?'companion':nativeMatrices[0]||''}
function resetMatrix(key){
  geneJob++;expressionMatrix=key;source=gene=null;markerSet=[];markerFocus='';
}
$('expressionMatrix').onchange=async()=>{
  pendingMarkers??={names:markerSet.map(m=>m.name),focus:markerFocus};
  resetMatrix($('expressionMatrix').value);
  try{await configureGene()}catch(error){report(error)}
};
let gene=null,source=null,molecules=null,geneJob=0;
function filePoints(){return molecules&&(!companion||$('pointSource').value==='file')?molecules:null}
let waitingForRegion=false,hoverIds=null;
let nativePoints=null,countSource=null;
const countValues=new Map(),targetInk=new Map();
// Transcript colours stay readable on H&E, on fluorescence and on the dark theme; each dot also gets a dark rim.
const txIds=['txStyle','txCells','txIsolated','txRadius','txNeighbours','txPlace','txOpacity','txSpread','txCloud'];
const targetColors=['#00b7ff','#ffcc00','#ff2fb3','#19e04b','#ff6a00','#8e5bff'];
function inkOf(name){
  if(!targetInk.has(name)){const used=new Set(gene?.targets?.map(t=>targetInk.get(t)));targetInk.set(name,targetColors.find(c=>!used.has(c))||targetColors[targetInk.size%targetColors.length])}
  return targetInk.get(name);
}
// Counts per cell for a target, used when the view is too wide to read every molecule.
function countsOf(name){
  if(countValues.has(name))return countValues.get(name);
  countValues.set(name,undefined);
  const current=study;
  countSource??=geneSource(current,'layers/counts').then(found=>found&&localCountSource(current,found)).catch(()=>null);
  countSource.then(async found=>{
    const index=found?found.names.indexOf(name):-1,values=index>=0?await found.read(index):null;
    if(study===current){countValues.set(name,values);tissue.refresh()}
  }).catch(()=>{if(study===current)countValues.set(name,null)});
}
// Transcript coordinates come from an attached companion or, failing that, the study's own points element.
function pointProvider(){return companion||nativePoints}
let groupedImages=null,groupMask=null,companion=null,attachmentJob=0,tsvIdentity=null;
function tissueScope(i){return (!regionMask||regionMask[i])&&(!groupMask||groupMask[i])}
function summaries(){
  if(!study||!mask)return;
  const markerCounts=(gene?.markers||[]).map(()=>({positive:0,measured:0}));
  let scoped=0, matching=0, embedded=0,positive=0,measured=0;
  for(let i=0;i<study.n;i++){
    if(mask[i]&&xy&&Number.isFinite(xy[2*i])&&Number.isFinite(xy[2*i+1]))embedded++;
    if(!tissueScope(i))continue;scoped++;if(!mask[i])continue;matching++;
    for(let k=0;k<markerCounts.length;k++){
      const v=gene.markers[k].values[i];if(Number.isFinite(v)){markerCounts[k].measured++;if(v>0)markerCounts[k].positive++}
    }
    if(gene?.values&&Number.isFinite(gene.values[i])){measured++;if(gene.values[i]>0)positive++}
  }
  $('tissueSummary').textContent=[region?.replace(/^cell_boundaries-/,''),layerSetting('Metadata value')?.value,
    number(matching)+' matching / '+number(scoped)+' cells',gene?.values?number(positive)+' positive / '+number(measured)+' measured':''].filter(Boolean).join(' · ');
  const stats=$('markerStats');stats.replaceChildren();
  if(markerCounts.length){
    const label=document.createElement('small');const tissueRegion=region===ALL_LAYERS?'All regions':region?.replace(/^cell_boundaries-/, '')||'All cells';
    label.textContent=['Positive in matching tissue cells',source?.matrix?matrixLabel(source.matrix):source?.units,tissueRegion,layerSetting('Metadata value')?.value].filter(Boolean).join(' · ');
    stats.append(label);
    markerCounts.forEach((c,k)=>{
      const row=document.createElement('div'),name=document.createElement('span'),value=document.createElement('span'),track=document.createElement('span'),bar=document.createElement('i');
      row.className='stat-row';name.textContent=gene.markers[k].name;track.className='stat-track';
      const pct=c.measured?100*c.positive/c.measured:0;bar.style.width=pct+'%';bar.style.background=geneColors[gene.markers[k].name]||channels[k];track.append(bar);
      value.textContent=c.measured?pct.toFixed(1)+'%':'Unavailable';row.title=number(c.positive)+' positive / '+number(c.measured)+' measured';const counts=document.createElement('small');counts.className='stat-counts';counts.textContent=row.title;
      row.append(name,track,value,counts);stats.append(row)
    })
  }
  const groups=$('groupStats');groups.replaceChildren();
  const focus=gene?.markers?.find(m=>m.name===gene.focus)||gene?.markers?.[0];
  if(focus&&annotation?.categories&&$('field').value){
    // Share of expressing cells and mean measured value per group of the current coloring, matching cells only.
    const k=annotation.categories.length,cells=new Uint32Array(k),hits=new Uint32Array(k),sums=new Float64Array(k);
    for(let i=0;i<study.n;i++){
      if(!mask[i])continue;const g=annotation.values[i],v=focus.values[i];
      if(g<0||!Number.isFinite(v))continue;cells[g]++;if(v>0){hits[g]++;sums[g]+=v}
    }
    const ranked=[...cells.keys()].filter(g=>cells[g]).sort((a,b)=>sums[b]/cells[b]-sums[a]/cells[a]).slice(0,12);
    const title=document.createElement('small'),field=$('field').value===TAG?'My tags':$('field').value;
    title.textContent=focus.name+' by '+field+(ranked.length<[...cells].filter(Boolean).length?' · top '+ranked.length+' by mean':'')+' · % expressing, mean '+(source?.units||'');
    groups.append(title);
    for(const g of ranked){
      const row=document.createElement('div'),name=document.createElement('span'),track=document.createElement('span'),bar=document.createElement('i'),value=document.createElement('span');
      const share=100*hits[g]/cells[g];
      row.className='stat-row';name.textContent=annotation.categories[g];name.title=annotation.categories[g];track.className='stat-track';
      bar.style.width=share+'%';bar.style.background=categoryColor(g);track.append(bar);
      value.textContent=share.toFixed(0)+'% · '+(sums[g]/cells[g]).toFixed(2);row.title=number(hits[g])+' of '+number(cells[g])+' cells';
      row.append(name,track,value);groups.append(row);
    }
  }
  $('embeddingSummary').textContent=number(embedded)+' matching cells with coordinates / '+number(finite)+' embedded';
}

let opacity=.35,borderWidth=.45,dark=false;
import {ALL_LAYERS,COMBINE,boundsOf,regionOverview,loadTissue,groupImages,regionsForValue} from './raster.js';
// Channels chosen for the combined morphology view, remembered while the page is open.
let mixTinted=true;
const channelMix=new Map(),mixColors=['#3d7dff','#ff3b3b','#19e04b','#ffcc00','#ff3fd0','#00d5ff'];
let storedColors=null,ramp=[],range=[0,1],rules=new Map(),demoActive=false,spatialVisible=true;
function color(i){if(!annotation)return '#57877c';let v=annotation.values[i];if(!Number.isFinite(v)||v<0&&annotation.categories)return '#929d98';if(annotation.categories)return categoryColor(v);return ramp[Math.max(0,Math.min(255,Math.round((v-range[0])/(range[1]-range[0]||1)*255)))]}
function categoryColor(i){if(storedColors?.[i])return storedColors[i];i%=360;return palette[i]||'hsl('+Math.round(i*137.51)+' 41% 53%)'}
const dots=new Map();
function dot(ink){
  if(!dots.has(ink)){
    const c=document.createElement('canvas');c.width=c.height=12;
    const brush=c.getContext('2d');brush.fillStyle=ink;brush.beginPath();brush.arc(6,6,5.8,0,Math.PI*2);brush.fill();
    dots.set(ink,c);
    return c
  }
  return dots.get(ink)
}
const scatterCache=new WeakMap();const widePlans=new WeakSet();
// While a gene is shown, cells without expression step back to a neutral grey so sparse signal stands out.
const baseGrey=()=>dark?'#2b363b':'#d9dedb';
// Automatic smoothing applies where cells overlap on screen: the embedding and the tissue overview. Outlines keep measured values.
function imageProgress(n){const el=$('imageStatus');if(!el)return;el.hidden=!n;el.textContent=!n?'':'Loading image · '+n+(n===1?' tile':' tiles')+' left'}
function geneView(spatial){if(!gene?.codes)return null;const view=gene.views?.[spatial?'tissue':'embedding'];return view&&!(gene.auto&&spatial&&!overviewNow)?view:gene}
function cellInk(i){
  const view=geneView(true);if(!view)return color(i);
  if(view.on[i])return view.colors[view.codes[i]];
  const under=$('geneBackground').value;return under==='cells'?color(i):under==='none'?'rgba(0,0,0,0)':baseGrey();
}
function inkKey(){
  const view=geneView(true);if(!view)return annotation;
  const key=$('geneBackground').value+dark;view.keys??=new Map();
  if(!view.keys.has(key))view.keys.set(key,{});return view.keys.get(key);
}
const embeddingSize=()=>Number($('embeddingDotSize').value);
const embeddingResolution=()=>Math.min(window.devicePixelRatio||1,2);
function scatter(ctx,coords,scale,bounds,spatial){
  if(!coords||!mask)return;
  const diameter=spatial?(study.n>50000?2.8:5.6):embeddingSize();
  const resolution=spatial?1:embeddingResolution();
  const view=geneView(spatial),under=view?$('geneBackground').value:'cells';
  const key=[...bounds,scale,diameter,resolution,dark,under].join(','),saved=scatterCache.get(coords);
  let bitmap=saved?.bitmap;
  const same=saved&&saved.mask===mask&&saved.annotation===annotation&&saved.region===(spatial?regionMask:null);
  const pane=spatial?tissue:embedding,ink=(i,pass)=>pass?(under==='grey'?baseGrey():color(i)):dark?'#39444a':'#c5ccc9';
  // One pixel value per cell, kept until the colouring changes, so each redraw only places dots.
  const style=[diameter,dark,under,inkKey()].join(',');
  let inks=same&&saved.inkStyle===style?saved.inks:null;
  if(!inks){inks=new Uint32Array(study.n);for(let i=0;i<study.n;i++)inks[i]=inkValue(ink(i,mask[i]))}
  // While a large scatter moves, rescale one picture of all points; exact dots return at rest.
  const makeWide=()=>{
    const now=scatterCache.get(coords),fresh=now&&now.mask===mask&&now.annotation===annotation&&now.region===(spatial?regionMask:null);
    let wide=fresh?now.wide:null;
    if(!wide||wide.style!==style){
      const box=extent(coords),fine=4096/Math.max(box[2]-box[0],box[3]-box[1],1e-9);
      wide={style,box,fine,bitmap:pointRaster(ctx,box,fine,Math.max(1,Math.min(12,Math.round(diameter*fine/pane.base))),plot=>{
        for(let pass=spatial||matched===study.n?1:0;pass<=1;pass++)for(let i=0;i<study.n;i++){
          if(mask[i]!==pass||(spatial&&regionMask&&!regionMask[i])||under==='none'&&pass)continue;
          const x=coords[2*i],y=coords[2*i+1];if(Number.isFinite(x)&&Number.isFinite(y))plot.raw(x,y,inks[i]);
        }
      })};
      scatterCache.set(coords,fresh?{...now,wide,inks,inkStyle:style}:{key:'',mask,annotation,region:spatial?regionMask:null,bitmap:null,wide,inks,inkStyle:style});
    }
    return wide;
  };
  if(pane.moving&&study.n>60000){
    const wide=makeWide();
    ctx.drawImage(wide.bitmap,wide.box[0],wide.box[1],wide.bitmap.width/wide.fine,wide.bitmap.height/wide.fine);return;
  }
  // Prepared while the view is still, so the first movement does not wait for it.
  if(study.n>60000&&!(same&&saved.wide?.style===style)&&!widePlans.has(coords)){
    widePlans.add(coords);const planned=study;
    (globalThis.requestIdleCallback||setTimeout)(()=>{widePlans.delete(coords);if(study===planned&&!pane.moving)makeWide()},{timeout:1500});
  }
  if(!same||saved.key!==key){
    bitmap=pointRaster(ctx,bounds,scale,diameter,plot=>{
      for(let pass=spatial||matched===study.n?1:0;pass<=1;pass++){
        for(let i=0;i<study.n;i++){
          if(mask[i]!==pass||(spatial&&regionMask&&!regionMask[i]))continue;
          const x=coords[2*i],y=coords[2*i+1];
          if(under==='none'&&pass)continue;
          if(x>=bounds[0]&&x<=bounds[2]&&y>=bounds[1]&&y<=bounds[3])plot.raw(x,y,inks[i]);
        }
      }
    },spatial?undefined:resolution);
    scatterCache.set(coords,{key,mask,annotation,region:spatial?regionMask:null,bitmap,wide:same?saved.wide:null,inks,inkStyle:style});
  }
  ctx.drawImage(bitmap,bounds[0],bounds[1],bitmap.width/(scale*resolution),bitmap.height/(scale*resolution));
}
const tissue=new Pane('tissue',(ctx,s,b)=>{
  if(!study)return;
  if(layer){$('overviewInfo').hidden=true;if(gene?.regions)gene.summaries=[];if(gene?.native){gene.inView=new Map();gene.wide=false}let crowded=false;layer.draw(ctx,{moving:tissue.moving,exact:tissue.exporting,overview:()=>{$('overviewInfo').hidden=false;crowded=true},bounds:b,visible:mask,color:cellInk,colorKey:inkKey(),image:groupedImages??image,opacity:gene?.native?{faint:Math.min(opacity,.18),outline:0,none:0,color:opacity}[$('txCells').value]:geneView(true)&&!overviewNow?Math.max(opacity,.9):opacity,borderWidth:gene?.native&&$('txCells').value==='none'?0:borderWidth,borderColor:dark?'rgba(226,232,236,.6)':'',geneOverlay:paintGene,missingOverlay:gene?.values?paintGene:null,showLabels:$('labelMasks').checked,showMissing:$('showMissing').checked,zoom:s},()=>{if(layer?.imageError)notice(layer.imageError);tissue.refresh()});if(layer.imageError)notice(layer.imageError);imageProgress(layer.imageLoading);if(crowded!==overviewNow){overviewNow=crowded;if(gene?.codes)tissue.refresh()}if(gene?.regions)$('pointSummary').textContent=gene.summaries.join(' · ');return}
  if(demoActive){
    if(spatialVisible)drawDemoImage(ctx);
    const trace=p=>{ctx.moveTo(p[0],p[1]);for(let j=2;j<p.length;j+=2)ctx.lineTo(p[j],p[j+1]);ctx.closePath()};
    ctx.globalAlpha=opacity;
    study.polygons.forEach((polygon,row)=>{if(mask[row]){ctx.beginPath();trace(polygon);ctx.fillStyle=color(row);ctx.fill()}});
    ctx.globalAlpha=1;ctx.lineWidth=borderWidth/s;ctx.strokeStyle='#66566498';
    ctx.beginPath();study.polygons.forEach(trace);ctx.stroke();paintGene(ctx,study.name,tissueXY,b,s);return
  }
  if(waitingForRegion)return;
  scatter(ctx,tissueXY,s,b,true);if(gene?.values)paintGene(ctx,region,tissueXY,b,s)
},p=>applyLasso(p,true));
const embedding=new Pane('embedding',(ctx,s,b)=>{scatter(ctx,xy,s,b,false);if(gene?.values)paintGene(ctx,null,xy,b,s)},p=>applyLasso(p,false));
let labelCache={};
embedding.overlay=(ctx,w,h)=>{
  if(!$('showLabels').checked||!xy||!annotation?.categories)return;
  if(labelCache.xy!==xy||labelCache.mask!==mask||labelCache.col!==annotation){
    const sums=new Map();
    for(let i=0;i<study.n;i++){
      const k=annotation.values[i],x=xy[2*i],y=xy[2*i+1];
      if(!mask[i]||k<0||!Number.isFinite(x)||!Number.isFinite(y))continue;
      if(!sums.has(k))sums.set(k,{x:0,y:0,n:0,name:annotation.categories[k]});
      const g=sums.get(k);g.x+=x;g.y+=y;g.n++;
    }
    const groups=sums.size>60?[]:[...sums.values()].filter(g=>g.n>1||sums.size<=50).sort((a,b)=>b.n-a.n);
    for(const g of groups){g.x/=g.n;g.y/=g.n}
    labelCache={xy,mask,col:annotation,groups}
  }
  drawLabels(ctx,labelCache.groups,embedding,w,h,dark)
};
const pickers=new WeakMap();
function installHover(pane,spatial){
  const c=pane.canvas,tip=document.createElement('div');tip.className='cell-tip';tip.hidden=true;c.parentElement.append(tip);
  let frame=0;
  const hide=()=>{cancelAnimationFrame(frame);tip.hidden=true};
  c.addEventListener('pointerleave',hide);c.addEventListener('pointerdown',hide);c.addEventListener('wheel',hide);
  c.addEventListener('pointermove',e=>{
    hide();if(e.buttons||pane.preview||(!annotation&&!gene))return;
    frame=requestAnimationFrame(()=>{
      const rect=c.getBoundingClientRect(),p=[e.clientX-rect.left,e.clientY-rect.top],[x,y]=pane.world(p);
      if(spatial&&gene?.native&&region!==ALL_LAYERS&&nativePoints?.ready(region)){
        const reach=6/pane.scale;let best=reach*reach,found=null;
        for(const block of nativePoints.blocks(region,[x-reach,y-reach,x+reach,y+reach]))for(const name of gene.targets){
          const xy=nativePoints.peek(block,name);if(!xy)continue;
          for(let k=0;k<xy.length;k+=2){const d=(xy[k]-x)**2+(xy[k+1]-y)**2;if(d<=best){best=d;found=[name,xy[k],xy[k+1]]}}
        }
        if(found){
          tip.textContent=found[0]+' transcript · x '+number(Math.round(found[1]))+' / y '+number(Math.round(found[2]));
          tip.hidden=false;tip.style.left=Math.max(0,Math.min(p[0]+12,rect.width-tip.offsetWidth))+'px';tip.style.top=Math.max(0,Math.min(p[1]+14,rect.height-tip.offsetHeight))+'px';return
        }
      }
      const records=spatial&&gene?.regions?.get(region)?.records;
      if(records){
        let near=-1,best=(5/pane.scale)**2;
        for(let i=0;i<records.byteLength;i+=16){
          const d=(records.getFloat32(i,true)-x)**2+(records.getFloat32(i+4,true)-y)**2;
          if(d<=best){near=i;best=d}
        }
        if(near>=0){
          const row=records.getInt32(near+8,true),fov=records.getUint16(near+12,true),z=records.getInt8(near+14),comp=pointProvider()?.compartments[records.getUint8(near+15)],bare=!companion;
          tip.textContent=[gene.name,'x '+number(records.getFloat32(near,true))+' / y '+number(records.getFloat32(near+4,true)),bare?'':'FOV '+fov,bare?'':'z '+z,comp,bare?'':row>=0?'cell '+(hoverIds?.[row]??row):'no linked study cell'].filter(Boolean).join(' · ');
          tip.hidden=false;tip.style.left=Math.max(0,Math.min(p[0]+12,rect.width-tip.offsetWidth))+'px';tip.style.top=Math.max(0,Math.min(p[1]+14,rect.height-tip.offsetHeight))+'px';return
        }
      }
      let row=-1;
      if(spatial&&layer)row=layer.hit(x,y);
      else if(spatial&&demoActive)row=study.polygons.findLastIndex(poly=>contains(poly,x,y));
      else{
        const coords=spatial?tissueXY:xy;if(!coords)return;
        if(!pickers.has(coords))pickers.set(coords,pointPicker(coords));
        row=pickers.get(coords)(x,y,5/pane.scale,mask,spatial,regionMask)
      }
      if(row<0)return;
      const v=annotation?.values[row];
      tip.textContent=!annotation?'':annotation.categories?(annotation.categories[v]??'Missing value'):$('field').value+' · '+(Number.isFinite(v)?number(v):'Missing value');
      if(gene?.values)tip.textContent+=(tip.textContent?' · ':'')+gene.markers.map(m=>m.name+' '+(Number.isFinite(m.values[row])?number(m.values[row])+' '+source.units:'unavailable')).join(' · ');
      tip.style.borderLeftColor=color(row);tip.hidden=false;
      tip.style.left=Math.max(0,Math.min(p[0]+12,rect.width-tip.offsetWidth))+'px';
      tip.style.top=Math.max(0,Math.min(p[1]+14,rect.height-tip.offsetHeight))+'px'
    })
  })
}
installHover(tissue,true);installHover(embedding,false);
function savePng(pane,label){
  if(!study)return;
  pane.exporting=true;try{pane.paintNow()}finally{pane.exporting=false}
  const c=pane.canvas,r=c.width/c.clientWidth,out=document.createElement('canvas');out.width=c.width;out.height=c.height;
  const pen=out.getContext('2d');pen.fillStyle=dark?'#0e1518':'#fff';pen.fillRect(0,0,out.width,out.height);pen.drawImage(c,0,0);
  const place=label==='tissue'?[region===ALL_LAYERS?'All regions':region?.replace(/^cell_boundaries[-_]/,''),layerSetting('Metadata value')?.value]:[$('embedding').value];
  const shown=gene?.name?gene.name+' ('+(source?.matrix?matrixLabel(source.matrix):source?.units||'transcripts')+')':$('field').value;
  const caption=[displayName(study.name),...place,shown].filter(Boolean).join(' · ');
  pen.font='600 '+13*r+'px "Source Sans",sans-serif';pen.textBaseline='middle';
  pen.fillStyle=dark?'rgba(14,21,24,.85)':'rgba(255,255,255,.85)';pen.fillRect(0,0,pen.measureText(caption).width+20*r,28*r);
  pen.fillStyle=dark?'#f1f4ef':'#162e36';pen.fillText(caption,10*r,14*r);
  out.toBlob(blob=>saveFile(blob,study.name.replace(/\.zarr$/i,'')+'-'+label+'.png'),'image/png');
}
for(const [pane,label] of [[tissue,'tissue'],[embedding,'embedding']]){
  const button=document.createElement('button');button.textContent='Save PNG';button.className='export';
  button.onclick=()=>savePng(pane,label);document.querySelector('[data-panel="'+label+'"]').append(button);
}
$('opacity').oninput=()=>{opacity=Number($('opacity').value)/100;$('opacityValue').textContent=Math.round(opacity*100)+'%';tissue.refresh()};
$('borderWidth').oninput=()=>{
  borderWidth=Number($('borderWidth').value);
  $('borderValue').textContent=borderWidth.toFixed(2)+' px';tissue.refresh()
};
$('showLabels').onchange=()=>embedding.refresh();
// Light or dark mode for the whole site. Follows the system setting until the visitor chooses.
function setTheme(mode,remember){
  dark=mode==='dark';document.documentElement.dataset.theme=mode;
  $('themeToggle').setAttribute('aria-pressed',String(dark));$('themeToggle').textContent=dark?'Light mode':'Dark mode';
  if(remember)try{localStorage.setItem('charu-theme',mode)}catch{}
  tissue.refresh();embedding.refresh();
}
$('themeToggle').onclick=()=>setTheme(dark?'light':'dark',true);
{
  let saved='';try{saved=localStorage.getItem('charu-theme')||''}catch{}
  const system=matchMedia('(prefers-color-scheme: dark)');
  setTheme(saved||(system.matches?'dark':'light'),false);
  system.addEventListener('change',e=>{let chosen='';try{chosen=localStorage.getItem('charu-theme')||''}catch{}if(!chosen)setTheme(e.matches?'dark':'light',false)});
}
function expand(on){
  $('tissuePanel').classList.toggle('expanded',on);$('expand').setAttribute('aria-expanded',String(on));
  $('expand').textContent=on?'Return to split view':'Expand tissue view'
}
$('expand').onclick=()=>expand(!$('tissuePanel').classList.contains('expanded'));
document.addEventListener('keydown',e=>{if(e.key==='Escape')expand(false)});
function applyLasso(p,spatial){
  if(!study)return;
  const coords=spatial?tissueXY:xy;if(!coords&&!layer)return;
  lasso=new Uint8Array(study.n);const bb=extent(p.flat());
  function test(i,x,y){if(x>=bb[0]&&x<=bb[2]&&y>=bb[1]&&y<=bb[3]&&inside(x,y,p))lasso[i]=1}
  if(spatial&&layer){for(const [i,[x,y]] of layer.centers)test(i,x,y)}
  else for(let i=0;i<study.n;i++){if(!spatial||!regionMask||regionMask[i])test(i,coords[i*2],coords[i*2+1])}
  updateMask();
}
$('labelMasks').onchange=$('showMissing').onchange=()=>tissue.refresh();
tissue.overlay=(ctx,w,h)=>{
  const um=study?.micronsPerUnit??study?.store?.display?.micronsPerUnit;
  if(!(um>0&&tissue.scale>0))return;
  const target=100*um/tissue.scale, decade=10**Math.floor(Math.log10(target));
  const length=([5,2,1].find(n=>n*decade<=target)||1)*decade,px=length*tissue.scale/um;
  ctx.save();ctx.fillStyle=dark?'rgba(14,21,24,.8)':'rgba(255,255,255,.85)';ctx.fillRect(10,h-39,px+16,32);ctx.fillStyle=dark?'#d9e6df':'#224939';
  ctx.fillRect(18,h-15,px,3);ctx.font='12px "Source Sans",sans-serif';ctx.fillText(Number(length.toPrecision(3))+' µm',18,h-20);ctx.restore()
};
function updateMask(){
  mask=new Uint8Array(study.n);mask.fill(1);
  for(const rule of rules.values()){const v=rule.col.values;for(let i=0;i<mask.length;i++)if(rule.set?!rule.set.has(v[i]):!(v[i]>=rule.min&&v[i]<=rule.max))mask[i]=0}
  matched=0;for(let i=0;i<mask.length;i++){if(lasso&&!lasso[i])mask[i]=0;matched+=mask[i]}
  $('count').textContent=number(matched)+' of '+number(study.n)+' cells match';
  $('detail').textContent=[...[...rules.keys()].map(key=>key===TAG?'My tags':key),...(lasso?['Cell selection']:[]),...(xy&&finite<study.n?[number(finite)+' cells have embedding coordinates']:[])].join(' · ')||(xy?'All cells shown':'No embedding selected');
  summaries();syncLegend();if(tagColumn)renderTags();
  $('clearFilter').hidden=!rules.size;$('clearSelection').hidden=!lasso;$('selectionInfo').textContent=lasso?'Lasso selection active.':'Use Lasso in either view to select cells.';tissue.refresh();embedding.refresh()
}
async function setColor(){
 const token=++colorJob,field=$('field').value;
 const [col,colors]=field?await Promise.all([study.getColumn(field),field===TAG?null:study.getPalette?.(field)]):[null,null];
 if(token!==colorJob)return;
 annotation=col;$('legendHint').hidden=!col?.categories;
 storedColors=colors?.map(c=>CSS.supports('color',c)&&!/^var\(|^(inherit|initial|unset|currentcolor|revert)$/i.test(c)?c:null);
 const el=$('legend');el.replaceChildren();
 if(col?.categories){
   const counts=new Uint32Array(col.categories.length);
   for(const v of col.values)if(v>=0)counts[v]++;
   categoryList(el,col.categories,(name,i,target=el)=>{
     const line=document.createElement('button'),dot=document.createElement('i'),label=document.createElement('span'),count=document.createElement('small');
     line.type='button';line.className='key';line.dataset.index=i;dot.style.background=categoryColor(i);label.textContent=name;count.textContent=number(counts[i]);
     line.classList.toggle('off',legendOff(i));line.setAttribute('aria-pressed',String(!!rules.get(field)?.set?.has(i)));
     line.onclick=()=>toggleLegend(i);
     line.append(dot,label,count);target.append(line)
   })
 }else if(col){
   let min=Infinity,max=-Infinity;
   for(const v of col.values)if(Number.isFinite(v)){min=Math.min(v,min);max=Math.max(v,max)}
   range=[min,max];
   const stops=storedColors?.filter(Boolean);
   const inks=stops?.length?stops:['#ede4a9','#237263'];
   const canvas=document.createElement('canvas');canvas.width=256;canvas.height=1;
   const ctx=canvas.getContext('2d'),gradient=ctx.createLinearGradient(.5,0,255.5,0);
   inks.forEach((ink,i)=>gradient.addColorStop(i/Math.max(1,inks.length-1),ink));
   ctx.fillStyle=gradient;ctx.fillRect(0,0,256,1);
   const pixels=ctx.getImageData(0,0,256,1).data;
   ramp=Array.from({length:256},(_,i)=>'rgba('+[...pixels.slice(4*i,4*i+3),pixels[4*i+3]/255].join(',')+')');
   const bar=document.createElement('div');bar.className='gradient';
   bar.style.background=inks.length===1?inks[0]:'linear-gradient(to right,'+inks.join(',')+')';
   el.append(bar,document.createTextNode(Number.isFinite(min)?min+' – '+max:'No finite values'))
 }
 tissue.refresh();embedding.refresh()
}
const legendOff=i=>{const rule=rules.get($('field').value);return !!rule?.set&&!rule.set.has(i)};
function syncLegend(){
  const chosen=rules.get($('field').value)?.set;
  for(const key of $('legend').querySelectorAll('.key')){key.classList.toggle('off',legendOff(+key.dataset.index));key.setAttribute('aria-pressed',String(!!chosen?.has(+key.dataset.index)))}
}
function toggleLegend(i){
  const field=$('field').value;if(!annotation?.categories||!field)return;
  const chosen=new Set(rules.get(field)?.set);
  if(chosen.has(i))chosen.delete(i);else chosen.add(i);
  if(chosen.size)rules.set(field,{col:annotation,set:chosen});else rules.delete(field);
  updateMask();if($('filterField').value===field)filterEditor().catch(report);
}
// CosMx exports store cell centers in global pixels (0.120280945 µm each). Use that for the scale bar
// when the study has no display calibration of its own.
async function calibrate(s){
  if(s.store.display?.micronsPerUnit||!s.spatial||!['CenterX_global_px','CenterY_global_px'].every(k=>s.fields.includes(k)))return;
  const [x,y]=await Promise.all([s.getColumn('CenterX_global_px'),s.getColumn('CenterY_global_px')]);
  for(let i=0;i<Math.min(s.n,500);i++)if(!(Math.abs(x.values[i]-s.spatial[2*i])<=1&&Math.abs(y.values[i]-s.spatial[2*i+1])<=1))return;
  s.micronsPerUnit=0.120280945;if(study===s)tissue.refresh();
}
function axes(){const box=$('dimensions');box.replaceChildren();const n=study.dimensions?.[$('embedding').value]||2;if(n<=2)return;['Horizontal','Vertical'].forEach((name,j)=>{const label=document.createElement('label'),s=document.createElement('select');label.textContent=name+' dimension';s.id='axis'+j;for(let i=0;i<n;i++)s.add(option(i,i+1));s.value=j;s.onchange=()=>setEmbedding().catch(report);label.append(s);box.append(label)})}
async function setEmbedding(){const token=++embJob,key=$('embedding').value;let data=null;if(key)plotStatus('embedding','Loading '+key+'…');try{data=key?await study.getEmbedding(key,+($('axis0')?.value||0),+($('axis1')?.value||1)):null}finally{if(token===embJob)plotStatus('embedding','')}if(token!==embJob)return;xy=data;finite=0;if(data)for(let i=0;i<data.length;i+=2)if(Number.isFinite(data[i])&&Number.isFinite(data[i+1]))finite++;embedding.fit(data?extent(data):[0,0,1,1]);updateMask();if(gene?.views&&$('geneMode').value==='cells')displayMarkers()}
function tableMenu(s){const box=$('tables');box.replaceChildren();if((s.tables?.length||0)<2)return;
 const picker=setting(box,'Observation table',s.tables.map(k=>option(k)),async name=>{
   $('open').disabled=true;picker.disabled=true;try{const {openStudy}=await import('./reader.js');const next=await openStudy(s.store,name);await show(next,false);tableMenu(next)}finally{$('open').disabled=false;picker.disabled=false}
 });picker.value=s.tableName
}
function categoryList(box,categories,append){
 const pageSize=80;
 if(categories.length<=pageSize){categories.forEach((value,index)=>append(value,index,box));return}
 const search=document.createElement('input');search.type='search';search.placeholder='Find a value…';search.setAttribute('aria-label','Find a category');box.append(search);
 const list=document.createElement('div');box.append(list);
 function refresh(){const q=search.value.toLowerCase();list.replaceChildren();let shown=0;
   for(let i=0;i<categories.length;i++){if(!String(categories[i]).toLowerCase().includes(q))continue;
     if(shown++===pageSize){const note=document.createElement('small');note.textContent='Search to narrow the results.';list.append(note);break}append(categories[i],i,list)}
 }
 search.oninput=refresh;refresh()
}
async function filterEditor(){const key=$('filterField').value,box=$('filters'),token=++filterJob;box.replaceChildren();if(!key)return;const col=await study.getColumn(key);if(token!==filterJob)return;
 if(col.categories){const chosen=new Set(rules.get(key)?.set);
 const all=document.createElement('button');all.textContent='Select all';all.onclick=()=>{
   rules.set(key,{col,set:new Set(col.categories.keys())});updateMask();filterEditor().catch(report)
 };box.append(all);categoryList(box,col.categories,(v,i,target=box)=>{const l=document.createElement('label'),cb=document.createElement('input');cb.type='checkbox';cb.checked=chosen.has(i);cb.onchange=()=>{if(cb.checked)chosen.add(i);else chosen.delete(i);rules.set(key,{col,set:chosen});updateMask()};l.append(cb,document.createTextNode(v));target.append(l)})}
 else{const inputs=['Minimum','Maximum'].map((t,i)=>{const l=document.createElement('label'),e=document.createElement('input');e.type='number';e.step='any';e.value=Number.isFinite(rules.get(key)?.[i?'max':'min'])?rules.get(key)[i?'max':'min']:'';l.append(t,e);box.append(l);return e});inputs.forEach(e=>e.oninput=()=>{const [a,b]=inputs.map(i=>i.value);if(a||b)rules.set(key,{col,min:a?+a:-Infinity,max:b?+b:Infinity});else rules.delete(key);updateMask()})}
}
function setting(parent,title,items,change){
 const l=document.createElement('label'),s=document.createElement('select');s.setAttribute('aria-label',title);l.append(title,s);replace(s,items);s.onchange=()=>Promise.resolve(change(s.value)).catch(report);parent.append(l);return s
}
async function layers(){
 const box=$('layers');box.replaceChildren();
 if(demoActive){setting(box,'Tissue background',[option('1','Simulated H&E'),option('0','Hide image')],v=>{spatialVisible=v==='1';tissue.refresh()});return}
 if(!study.regionKey){box.textContent=study.spatial?'Cell centers':'No spatial coordinates available';return}
 const current=study,col=await study.getColumn(study.regionKey);if(current!==study)return;regionCodes=col.values;
 const names=col.categories||[];if(!names.length)return;
 const picker=setting(box,'Tissue region',[option(ALL_LAYERS,'Select all regions'),...names.map(n=>option(n,n.replace(/^cell_boundaries[-_]/,'')))],v=>changeRegion(v,col,{field:layerSetting('Group images by')?.value,value:layerSetting('Metadata value')?.value,type:image}));picker.value=names[0];await changeRegion(picker.value,col)
}
async function changeRegion(name,col,requestedGroup){
 const token=++regionJob;waitingForRegion=false;
 region=name;layer=null;image='';groupedImages=groupMask=null;
 const index=col.categories.indexOf(name);regionMask=Uint8Array.from(col.values,v=>name===ALL_LAYERS||v===index);
 if(tissueXY)tissue.fit(extent(tissueXY,regionMask));summaries();
 const box=$('layers');while(box.children.length>1)box.lastChild.remove();
 const status=document.createElement('small');status.textContent='Opening region boundaries…';box.append(status);plotStatus('tissue','Loading cell outlines…');
 try{
 const all=name===ALL_LAYERS;
 let data;
 if(all){
   const entries=[];
   for(const n of col.categories){
     status.textContent='Opening region '+(entries.length+1)+' of '+col.categories.length+'…';plotStatus('tissue',status.textContent);
     entries.push({name:n,layer:await loadTissue(study,n)});
     if(token!==regionJob)return;
   }
   data=regionOverview(entries)
 }else data=await loadTissue(study,name);
 if(token!==regionJob)return;
 layer=data;status.remove();plotStatus('tissue','');const imgs=data.images||[];
 const imageBounds=()=>image===ALL_LAYERS?boundsOf([data.bounds,...imgs.map(im=>im.bounds)]):imgs.find(im=>im.name===image)?.bounds||data.bounds;
 {
   const fields=await study.groupingFields();
   if(token!==regionJob)return;
   const field=setting(box,'Group images by',[option('','No grouping'),...fields.map(f=>option(f))],setupField);
   const group=setting(box,'Metadata value',[option('','Choose a value…')],selectGroup);
   const search=document.createElement('input');search.type='search';search.placeholder='Find a metadata value…';
   search.setAttribute('aria-label','Search metadata values');group.before(search);search.hidden=true;
   let groupColumn,job=0,grouped=null,helpers={},valuesList=[];
   function listValues(preferred){
     const query=search.value.trim().toLowerCase();
     const shown=search.hidden?valuesList:valuesList.filter(v=>v.toLowerCase().includes(query)).slice(0,100);
     if(preferred&&!shown.includes(preferred)&&valuesList.includes(preferred))shown.unshift(preferred);
     replace(group,[option('','Choose a value…'),...shown.map(v=>option(v))]);
     if(preferred&&shown.includes(preferred))group.value=preferred;
   }
   search.oninput=()=>listValues(group.value);
   const picker=setting(box,'Tissue image',[],selectImage);picker.parentElement.hidden=!imgs.length;
   async function setupField(){
     const request=++job;
     valuesList=[];search.hidden=true;search.value='';groupColumn=null;grouped=null;groupMask=null;group.value='';group.parentElement.hidden=!field.value;
     replace(group,[option('','Choose a value…')]);setImages(null);
     if(!field.value)return;
     const current=study;
     const [column,...extra]=await Promise.all([current.getColumn(field.value),...['fov','slide','core_id'].map(k=>current.fields.includes(k)?current.getColumn(k):null)]);
     if(request!==job||token!==regionJob)return;
     groupColumn=column;helpers=Object.fromEntries(['fov','slide','core_id'].map((k,i)=>[k,extra[i]]));
     const values=new Set();
     for(let i=0;i<column.values.length;i++){
       if(!regionMask[i])continue;
       const v=column.categories?column.categories[column.values[i]]:column.values[i];
       if(v!=null&&v!==''&&(typeof v!=='number'||Number.isFinite(v)))values.add(String(v))
     }
     valuesList=[...values].sort(new Intl.Collator(undefined,{numeric:true}).compare);
     search.hidden=valuesList.length<=300;listValues(requestedGroup?.value);
     group.ensureValue=value=>listValues(value);
   }
   async function selectGroup(){
     grouped=group.value&&groupColumn?groupImages(imgs,data.centers,groupColumn,group.value,helpers,regionMask):null;
     groupMask=grouped?Uint8Array.from(groupColumn.values,v=>String(groupColumn.categories?groupColumn.categories[v]:v)===group.value):null;
     setImages(grouped)
   }
   function setImages(result){
     const list=result?result.images:imgs;
     const types=[...new Set(list.flatMap(im=>Object.keys(im.types)))].sort((a,b)=>a.localeCompare(b));
     const previous=image;
     replace(picker,[...types.map(t=>option(t)),option('','Hide background')]);
     picker.value=types.includes(previous)?previous:types[0]||'';
     selectImage(picker.value);
     tissue.fit(result?.bounds||data.bounds);summaries();
   }
   const mixBox=document.createElement('div');mixBox.className='channel-mix';mixBox.hidden=true;box.append(mixBox);
   function mixControls(list){
     const labels=[...new Set(list.flatMap(im=>Object.entries(im.types).filter(([,v])=>Number.isInteger(v)).map(([k])=>k.replace('Morphology · ',''))))];
     mixBox.replaceChildren();
     labels.forEach((name,i)=>{
       if(!channelMix.has(name))channelMix.set(name,{on:/dna|dapi/i.test(name)||i<2,hex:/dna|dapi/i.test(name)?mixColors[0]:mixColors[1+channelMix.size%(mixColors.length-1)]});
       const state=channelMix.get(name),row=document.createElement('label'),tick=document.createElement('input'),tint=document.createElement('input');
       tick.type='checkbox';tick.checked=state.on;tint.type='color';tint.value=state.hex;tint.setAttribute('aria-label','Colour for '+name);
       tick.onchange=()=>{state.on=tick.checked;selectImage(image)};tint.onchange=()=>{state.hex=tint.value;selectImage(image)};
       tint.hidden=!mixTinted;row.append(tick,document.createTextNode(' '+name+' '),tint);mixBox.append(row);
     });
     // Without colours every chosen channel is added in white, as a plain greyscale image.
     const plain=document.createElement('label'),toggle=document.createElement('input');toggle.type='checkbox';toggle.checked=mixTinted;
     toggle.onchange=()=>{mixTinted=toggle.checked;selectImage(image)};plain.append(toggle,document.createTextNode(' Colour each channel'));mixBox.append(plain);
   }
   function selectImage(key){
     image=key;
     const list=grouped?grouped.images:imgs;
     mixBox.hidden=key!==COMBINE;if(key===COMBINE)mixControls(list);
     const mixed=im=>Object.entries(im.types).filter(([name,v])=>Number.isInteger(v)&&channelMix.get(name.replace('Morphology · ',''))?.on).map(([name,v])=>({c:v,hex:mixTinted?channelMix.get(name.replace('Morphology · ','')).hex:'#ffffff'}));
     groupedImages=new Map(list.filter(im=>Object.hasOwn(im.types,key)).map(im=>[im.name,im.types[key]==='mix'?mixed(im):im.types[key]]));
     tissue.refresh();
   }
   picker.restoreType=old=>{
     if(!old||[...picker.options].some(o=>o.value===old))picker.value=old;
     else if(old==='__fovs__'&&[...picker.options].some(o=>o.value==='Morphology'))picker.value='Morphology';
     else if(old==='__he__'&&[...picker.options].some(o=>o.value==='H&E'))picker.value='H&E';
     else{
       const previous=imgs.find(im=>im.name===old);
       if(previous)picker.value=Object.keys(previous.types)[0];
     }
     selectImage(picker.value)
   };
   field.value=requestedGroup?.field||'';
   await setupField();if(token!==regionJob)return;
   if(requestedGroup?.field&&valuesList.includes(requestedGroup.value)){group.value=requestedGroup.value;await selectGroup()}
   if(requestedGroup?.type)picker.restoreType(requestedGroup.type)
 }
 const info=document.createElement('small');info.id='layerInfo';const missing=regionMask.reduce((sum,v)=>sum+v,0)-data.matched;info.textContent=number(data.matched)+' linked outlines'+(!imgs.length?' · no tissue images in this region':'')+(missing?' · '+number(missing)+' cells without outlines':'');box.append(info);
 if(!imgs.length&&!requestedGroup)tissue.fit(imageBounds())
 }catch(e){if(token===regionJob){plotStatus('tissue','');notice('Cell outlines could not be loaded, so cell centers are shown. '+e.message);status.textContent='Showing cell centers. '+e.message;tissue.refresh()}}
}
async function show(s,isDemo,autoAttach=false){
 waitingForRegion=!!s.regionKey&&!isDemo;hoverIds=null;resetGene();$('transcriptChoice').hidden=true;$('pointSource').value='indexed';companion?.close();companion=tsvIdentity=groupMask=null;nativePoints?.close();nativePoints=null;countSource=null;countValues.clear();targetInk.clear();nativePointSource(s.store).then(found=>{if(study!==s){found?.close();return}nativePoints=found;if(found)found.onchange=()=>tissue.refresh();if(found&&$('geneMode').value==='molecules')configureGene().catch(report)}).catch(()=>{});attachmentJob++;$('companionFile').value='';$('companionStatus').textContent='Attach indexed counts and transcript coordinates.';$('labelMasks').checked=$('assignedOnly').checked=$('showMissing').checked=false;$('exportScope').value='study';study=s;demoActive=isDemo;regionJob++;filterJob++;colorJob++;embJob++;rules.clear();lasso=regionMask=layer=annotation=xy=null;region='';image='';finite=0;tissueXY=s.spatial;spatialVisible=true;
 // Verify native counts while Chrome renders the embedding and loads the first region.
 plotStatus('tissue','');plotStatus('embedding','');stage('','Reading the cell table…');
 const matrices=isDemo?[]:await availableGeneMatrices(s);if(study!==s)return;
 const categorical=isDemo?[]:await s.groupingFields();if(study!==s)return;
 nativeMatrices=matrices;
 expressionMatrix=defaultMatrix();
 const isSlim=!isDemo&&s.name==='main_sp_slim.zarr'&&s.n===344430&&
   (await studyFingerprint(s)).idHash==='e3843bb20adb3961608f6c336bc4fa254221c6c77240ed6c2e4f4f232603d53c';
 if(study!==s)return;slimMatrix=isSlim;
 const startupMatrix=expressionMatrix;
 const nativeReady=autoAttach&&expressionMatrix?(async()=>{
   if(await (s.store.rangeFile || s.store.file)('_viewer/study.charu'))return null;
   return localCountSource(s,await geneSource(s,startupMatrix));
 })().catch(error=>({error})):null;
 $('studyName').textContent=displayName(s.name);$('source').textContent=(isDemo?'Synthetic example study':s.store.remote?'Hosted study':'Local folder')+' · '+s.name;$('linkBox').hidden=!s.store.url;$('total').textContent=number(s.n)+' cells';
 tagColumn={categories:[],values:new Int32Array(s.n).fill(-1)};tagLabels=null;regionCodes=totals=totalsJob=null;totalsField=['nCount_RNA','total_counts','n_counts','nCount_Spatial'].find(f=>s.fields.includes(f))||'';
 if(!s.tagged){const base=s.getColumn;s.getColumn=field=>field===TAG?Promise.resolve(tagColumn):base(field);s.tagged=true}
 replace($('field'),[option('','Choose metadata…'),...s.fields.map(k=>option(k)),option(TAG,'My tags')]);
 // Default coloring: the tissue core when the table has one, otherwise the first categorical column.
 $('field').value=isDemo?'Cell type':[s.store.startup?.view?.color,'core_str','core_id'].find(k=>k&&categorical.includes(k))||categorical[0]||'';showControls(isDemo?'markers':'cells');
 replace($('filterField'),[option('','Choose a field…'),...s.fields.map(k=>option(k)),option(TAG,'My tags')]);renderTags();$('tagStatus').textContent='Draw a Lasso, then name the selection. Click a tag to show only its cells.';$('filters').replaceChildren();
 replace($('embedding'),s.embeddings.length?s.embeddings.map(k=>option(k)):[option('','No stored embedding')]);if(s.embeddings.includes('X_umap'))$('embedding').value='X_umap';axes();
 tissue.fit(tissueXY?extent(tissueXY):[0,0,1,1]);updateMask();
 document.body.classList.remove('awaiting-study');openingStatus(null);notice('');calibrate(s).catch(()=>{});if(!isDemo)restoreTags(s).catch(()=>{});
 await Promise.all([setColor(),setEmbedding()]);
 if(study!==s)return;
 embedding.paintNow();
 $('embeddingPlot').dispatchEvent(new CustomEvent('study-painted',{detail:{cells:finite}}));
 await new Promise(resolve=>setTimeout(resolve,0));
 if(study!==s)return;
 const loadIndex=async()=>{
   if(!autoAttach)return;
   const file=await (s.store.rangeFile || s.store.file)('_viewer/study.charu');if(study!==s)return;
   if(file){await attachCompanion(file,false);return}
   const native=await nativeReady;if(study!==s)return;
   if(native?.error)throw native.error;
   if(native&&expressionMatrix===native.matrix&&!$('geneMode').value){
     source=native;if(native.indexError)notice(native.indexError+' Using native matrix reads.');
     $('geneMode').value='cells';await configureGene();

     return;
   }
   if(!await s.store.file(s.tablePath+'/X/zarr.json')&&!await s.store.file(s.tablePath+'/layers/counts/data/zarr.json')&&study===s)
     $('companionStatus').textContent='This folder contains cell metadata and geometry. Attach its matching counts and transcript index here.';
 };
 await Promise.all([layers(),loadIndex()]);
}
async function loadLocal(store,token=++opening){
 stage(displayName(store.name),'Reading study metadata…');$('welcomeOpen').disabled=$('open').disabled=true;
 try{const {openStudy}=await import('./reader.js');
 const start=await store.file('_viewer/start.json');
 if(start){store.startup=JSON.parse(await start.text());for(const [k,v] of Object.entries(store.startup.metadata||{}))store.metadata.set(k,Promise.resolve(v))}
 const [s,display]=await Promise.all([openStudy(store),store.file('_viewer/display.json')]);
 if(display){
   store.display=JSON.parse(await display.text());
   for(const [key,value] of Object.entries(store.display.metadata||{}))store.metadata.set(key,Promise.resolve(value));
 }
 if(token!==opening)return;
 await show(s,false,true);if(token!==opening)return;tableMenu(s);}

 catch(e){if(token===opening)report(e)}finally{if(token===opening)$('welcomeOpen').disabled=$('open').disabled=false}
}
$('open').onclick=async()=>{try{if(!window.showDirectoryPicker){$('folder').click();return}const h=await window.showDirectoryPicker({mode:'read'});const {LocalStore}=await import('./reader.js');await loadLocal(LocalStore.fromHandle(h))}catch(e){if(e.name==='SecurityError')$('folder').click();else if(e.name!=='AbortError')report(e)}};
$('folder').onchange=async e=>{try{const files=e.target.files;if(files.length){const {LocalStore}=await import('./reader.js');await loadLocal(LocalStore.fromFiles(files))}}catch(e){report(e)}finally{$('folder').value=''}};
$('field').onchange=()=>setColor().catch(report);$('embedding').onchange=()=>{axes();return setEmbedding().catch(report)};
$('filterField').onchange=()=>filterEditor().catch(report);$('clearFilter').onclick=()=>{rules.clear();updateMask();filterEditor().catch(report)};
$('clearSelection').onclick=()=>{lasso=null;updateMask()};
$('help').onclick=()=>$('guide').showModal();$('closeGuide').onclick=()=>$('guide').close();
function saveFile(blob,name){const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000)}
$('download').onclick=async()=>{try{
 const units=source?.units,current=study,scope=$('exportScope').value,missing=new Set(layer?.missingRows||[]);
 if(scope==='missing'&&!layer)throw Error('Wait for the region boundaries before exporting missing outlines.');
 const m=mask.map((v,i)=>v&&(scope==='study'||tissueScope(i)&&(scope!=='missing'||missing.has(i))));
 const exported=gene?.markers||[], ids=study.getIds?await study.getIds():null;
 const keys=[current.regionKey,current.instanceKey].filter(Boolean),cols=await Promise.all(keys.map(k=>current.getColumn(k)));
 const tagged=tagColumn?.categories.length?tagColumn:null;
 const esc=v=>'"'+String(v??'').replaceAll('"','""')+'"';const lines=[['observation_id',...keys,...(tagged?['viewer_tag']:[]),...exported.map(m=>m.name+' ('+units+')')].map(esc).join(',')];
 for(let i=0;i<m.length;i++)if(m[i])lines.push([ids?.[i]??i+1,...cols.map(col=>col.categories?.[col.values[i]]??col.values[i]),...(tagged?[tagged.categories[tagged.values[i]]??'']:[]),...exported.map(m=>Number.isFinite(m.values[i])?m.values[i]:'unavailable')].map(esc).join(','));
 saveFile(new Blob([lines.join('\n')],{type:'text/csv'}),'selected-cells.csv')
 }catch(e){report(e)}};
$('welcomeOpen').onclick=()=>$('open').click();
// ---- Cell tags: name a selection, keep it in this browser, export it for the study table ----
function deleteTag(k){
  const values=tagColumn.values,name=tagColumn.categories[k];
  for(let i=0;i<values.length;i++){if(values[i]===k)values[i]=-1;else if(values[i]>k)values[i]--}
  tagColumn.categories.splice(k,1);rules.delete(TAG);$('tagStatus').textContent='Deleted tag “'+name+'”.';tagsChanged();updateMask();
}
function renderTags(){
  const counts=tagColumn.categories.map(()=>0);for(const v of tagColumn.values)if(v>=0)counts[v]++;
  const shownTags=rules.get(TAG)?.set;
  $('tagView').hidden=!tagColumn.categories.length;$('showAllCells').disabled=!shownTags&&!lasso;
  replace($('tagNames'),tagColumn.categories.map(name=>option(name)));
  $('exportTags').disabled=!tagColumn.categories.length;
  $('tagList').replaceChildren(...tagColumn.categories.map((name,k)=>{
    const chip=document.createElement('span'),label=document.createElement('button'),count=document.createElement('small'),remove=document.createElement('button');
    const only=shownTags?.size===1&&shownTags.has(k);
    chip.className='tag-chip';label.textContent=name;count.textContent=number(counts[k]);label.title='Show only the cells tagged '+name;label.setAttribute('aria-pressed',String(!!shownTags?.has(k)));
    label.onclick=()=>showTags(only?null:[k]).catch(report);label.append(count);remove.textContent='×';remove.setAttribute('aria-label','Delete tag '+name);
    remove.onclick=()=>deleteTag(k);
    chip.append(label,remove);return chip;
  }));
}
// Show only the cells of some tags (or every cell again), and bring them into the tissue view.
async function showTags(keys){
  lasso=null;
  if(!keys){rules.delete(TAG);updateMask();$('tagStatus').textContent='Showing all cells.';return}
  const wanted=new Set(keys),values=tagColumn.values;
  rules.set(TAG,{col:tagColumn,set:wanted});
  if(study.regionKey&&regionMask){
    let here=0;for(let i=0;i<study.n;i++)if(wanted.has(values[i])&&regionMask[i])here++;
    if(!here){
      // None of these cells are in the region on screen: switch to the region that holds most of them.
      const col=await study.getColumn(study.regionKey),perRegion=new Map();
      for(let i=0;i<study.n;i++)if(wanted.has(values[i]))perRegion.set(col.values[i],(perRegion.get(col.values[i])||0)+1);
      const best=[...perRegion].sort((a,b)=>b[1]-a[1])[0],picker=layerSetting('Tissue region');
      if(best&&picker){picker.value=col.categories[best[0]];await picker.onchange()}
    }
  }
  updateMask();
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity,shown=0;
  for(let i=0;i<study.n;i++){
    if(!wanted.has(values[i])||(regionMask&&!regionMask[i]))continue;
    const at=layer?.centers?.get(i)||(tissueXY?[tissueXY[2*i],tissueXY[2*i+1]]:null);
    if(!at||!Number.isFinite(at[0])||!Number.isFinite(at[1]))continue;
    x0=Math.min(x0,at[0]);x1=Math.max(x1,at[0]);y0=Math.min(y0,at[1]);y1=Math.max(y1,at[1]);shown++;
  }
  if(shown){
    const c=tissue.canvas,span=Math.max(x1-x0,y1-y0,1)*1.8;
    tissue.center=[(x0+x1)/2,(y0+y1)/2];tissue.scale=Math.min(tissue.base*500,Math.min(c.clientWidth,c.clientHeight)/span);tissue.refresh();
  }
  $('tagStatus').textContent='Showing only '+(keys.length===1?'“'+tagColumn.categories[keys[0]]+'”':'tagged cells')+'. Click the tag again, or Show all cells, to return.';
}
$('showTagged').onclick=()=>showTags(tagColumn.categories.map((_,k)=>k)).catch(report);
$('showAllCells').onclick=()=>showTags(null).catch(report);
function tagsChanged(save=true){
  tagColumn={categories:tagColumn.categories,values:tagColumn.values};tagLabels=null;renderTags();
  if(save)saveTags().catch(()=>{});
  if($('field').value===TAG)setColor().catch(report);else tissue.refresh();
  if($('filterField').value===TAG)filterEditor().catch(report);
}
async function saveTags(){
  if(demoActive)return;
  const current=study,column=tagColumn;
  try{
    const {idHash}=await studyFingerprint(current);
    const rows=column.categories.map(()=>[]);column.values.forEach((v,i)=>{if(v>=0)rows[v].push(i)});
    if(column.categories.length)localStorage.setItem('charu-tags:'+idHash,JSON.stringify({n:current.n,names:column.categories,rows}));
    else localStorage.removeItem('charu-tags:'+idHash);
  }catch(error){if(study===current)$('tagStatus').textContent+=' Could not keep tags in this browser; export them to save.'}
}
async function restoreTags(s){
  const {idHash}=await studyFingerprint(s);
  let saved;try{saved=JSON.parse(localStorage.getItem('charu-tags:'+idHash)||'null')}catch{}
  if(study!==s||!saved||saved.n!==s.n||!Array.isArray(saved.names)||tagColumn.categories.length)return;
  saved.names.forEach((name,k)=>{tagColumn.categories.push(String(name));for(const i of saved.rows?.[k]||[])if(Number.isInteger(i)&&i>=0&&i<s.n)tagColumn.values[i]=k});
  $('tagStatus').textContent='Restored '+saved.names.length+' tag'+(saved.names.length===1?'':'s')+' kept in this browser.';tagsChanged(false);
}
$('applyTag').onclick=()=>{
  if(!study)return;
  const name=$('tagName').value.trim();
  if(!name){$('tagStatus').textContent='Type a tag name first.';$('tagName').focus();return}
  if(!lasso){$('tagStatus').textContent='Select cells first: use Lasso in either view, or Select by cell ID.';return}
  let k=tagColumn.categories.indexOf(name);if(k<0)k=tagColumn.categories.push(name)-1;
  let count=0;for(let i=0;i<study.n;i++)if(mask[i]){tagColumn.values[i]=k;count++}
  $('tagStatus').textContent=number(count)+' cells tagged “'+name+'”. Kept in this browser; use Export tags to save them.';tagsChanged();
};
$('tagName').onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();$('applyTag').click()}};
const csvFields=line=>{const out=[];let field='',quoted=false;for(let i=0;i<line.length;i++){const c=line[i];if(c==='"'){if(quoted&&line[i+1]==='"'){field+='"';i++}else quoted=!quoted}else if(c===','&&!quoted){out.push(field);field=''}else field+=c}out.push(field);return out};
$('exportTags').onclick=async()=>{try{
  const ids=await studyIds(),quote=v=>'"'+String(v).replaceAll('"','""')+'"',lines=['observation_id,viewer_tag'];
  tagColumn.values.forEach((v,i)=>{if(v>=0)lines.push(quote(ids[i])+','+quote(tagColumn.categories[v]))});
  saveFile(new Blob([lines.join('\n')+'\n'],{type:'text/csv'}),study.name.replace(/\.zarr$/i,'')+'-tags.csv');
}catch(e){report(e)}};
$('importTags').onclick=()=>$('tagFile').click();
$('tagFile').onchange=async e=>{try{
  const file=e.target.files[0],current=study;if(!file||!current)return;
  const lines=(await file.text()).split(/\r?\n/).filter(line=>line.trim()),header=csvFields(lines[0].replace(/^\uFEFF/,'')).map(h=>h.trim());
  const idAt=header.indexOf('observation_id'),tagAt=header.findIndex(h=>h==='viewer_tag'||h==='tag');
  if(idAt<0||tagAt<0)throw Error('The tag file needs observation_id and viewer_tag columns.');
  const ids=await studyIds();if(study!==current)return;
  const rowOf=new Map(ids.map((id,i)=>[id,i]));let found=0,missing=0;
  for(const line of lines.slice(1)){
    const fields=csvFields(line),row=rowOf.get(fields[idAt]),name=(fields[tagAt]||'').trim();
    if(row===undefined||!name){missing++;continue}
    let k=tagColumn.categories.indexOf(name);if(k<0)k=tagColumn.categories.push(name)-1;
    tagColumn.values[row]=k;found++;
  }
  $('tagStatus').textContent=number(found)+' tagged cells imported'+(missing?' · '+number(missing)+' rows did not match this study':'')+'.';tagsChanged();
}catch(error){report(error)}finally{e.target.value=''}};
// ---- Right-click or press-and-hold menu: the actions that apply at that spot ----
function cellAt(pane,spatial,e){
  const rect=pane.canvas.getBoundingClientRect(),[x,y]=pane.world([e.clientX-rect.left,e.clientY-rect.top]);
  if(spatial&&layer)return layer.hit(x,y);
  if(spatial&&demoActive)return study.polygons.findLastIndex(poly=>contains(poly,x,y));
  const coords=spatial?tissueXY:xy;if(!coords)return -1;
  if(!pickers.has(coords))pickers.set(coords,pointPicker(coords));
  return pickers.get(coords)(x,y,5/pane.scale,mask,spatial,regionMask);
}
function flash(message){notice(message);setTimeout(()=>{if($('notice').textContent===message)notice('')},2200)}
async function copyText(text,done){try{await navigator.clipboard.writeText(text);flash(done)}catch{notice(text)}}
function zoomTissue(test){
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity,shown=0;
  for(let i=0;i<study.n;i++){
    if(!test(i)||(regionMask&&!regionMask[i]))continue;
    const at=layer?.centers?.get(i)||(tissueXY?[tissueXY[2*i],tissueXY[2*i+1]]:null);
    if(!at||!Number.isFinite(at[0])||!Number.isFinite(at[1]))continue;
    x0=Math.min(x0,at[0]);x1=Math.max(x1,at[0]);y0=Math.min(y0,at[1]);y1=Math.max(y1,at[1]);shown++;
  }
  if(!shown){flash('None of those cells are in this tissue region.');return}
  const c=tissue.canvas,span=Math.max(x1-x0,y1-y0,1)*1.8;
  tissue.center=[(x0+x1)/2,(y0+y1)/2];tissue.scale=Math.min(tissue.base*500,Math.min(c.clientWidth,c.clientHeight)/span);tissue.refresh();
}
function focusTagInput(){
  showControls('cells');document.querySelector('#compactNav [data-view=controls]').click();
  $('tagName').scrollIntoView({block:'center'});$('tagName').focus();
}
const menu=$('contextMenu');
function closeMenu(){menu.hidden=true;menu.replaceChildren()}
async function openMenu(e,pane,spatial){
  if(!study)return;
  pane.path=pane.last=null;
  const row=cellAt(pane,spatial,e),items=[],field=$('field').value;
  const add=(label,action)=>items.push({label,action}),rule=()=>{if(items.length&&items.at(-1)!=='-')items.push('-')};
  let head='';
  if(row>=0){
    const ids=study.getIds?await Promise.race([study.getIds(),new Promise(done=>setTimeout(done,250))]):null,id=ids?.[row];
    const v=annotation?.values[row],group=annotation?.categories&&v>=0?annotation.categories[v]:null;
    head=[id?'Cell '+id:'Cell',group].filter(Boolean).join(' · ');
    if(id)add('Copy cell ID',()=>copyText(id,'Cell ID copied.'));
    if(group!=null)add('Show only '+group,()=>{rules.set(field,{col:annotation,set:new Set([v])});updateMask();if($('filterField').value===field)filterEditor().catch(report)});
    const tag=tagColumn.values[row];
    if(tag>=0){
      add('Show only tag “'+tagColumn.categories[tag]+'”',()=>showTags([tag]).catch(report));
      add('Remove tag from this cell',()=>{tagColumn.values[row]=-1;if(tagColumn.values.includes(tag)){tagsChanged();updateMask()}else deleteTag(tag)});
    }
    add('Select this cell',()=>{lasso=new Uint8Array(study.n);lasso[row]=1;updateMask()});
    rule();
  }
  if(lasso){
    add('Tag selected cells…',focusTagInput);
    add('Zoom to selection',()=>zoomTissue(i=>mask[i]));
    add('Export selected cells (CSV)',()=>$('download').click());
    add('Clear selection',()=>$('clearSelection').click());
    rule();
  }
  if(tagColumn.categories.length)add('Show all tagged cells',()=>$('showTagged').click());
  if(rules.size||lasso)add('Show all cells',()=>{rules.clear();lasso=null;updateMask();filterEditor().catch(report)});
  rule();
  const bar=document.querySelector('[data-panel="'+pane.id+'"]'),tool=name=>[...bar.querySelectorAll('button')].find(b=>b.textContent===name);
  const rect=pane.canvas.parentElement.getBoundingClientRect(),at=[e.clientX-rect.left,e.clientY-rect.top];
  add(pane.mode==='Lasso'?'Switch to Pan':'Draw a Lasso selection',()=>tool(pane.mode==='Lasso'?'Pan':'Lasso').click());
  add('Zoom in here',()=>pane.zoom(2.5,at));
  add('Fit whole view',()=>pane.fit());
  add('Save PNG',()=>savePng(pane,pane.id));
  if(spatial)add($('tissuePanel').classList.contains('expanded')?'Return to split view':'Expand tissue view',()=>$('expand').click());
  rule();
  if(study.store.url)add('Copy link to this view',()=>$('copyLink').click());
  add(dark?'Switch to light mode':'Switch to dark mode',()=>$('themeToggle').click());
  menu.replaceChildren();
  if(head){const title=document.createElement('div');title.className='ctx-head';title.textContent=head;menu.append(title)}
  for(const item of items){
    if(item==='-'){menu.append(document.createElement('hr'));continue}
    const button=document.createElement('button');button.type='button';button.setAttribute('role','menuitem');button.textContent=item.label;
    button.onclick=()=>{closeMenu();try{Promise.resolve(item.action()).catch(report)}catch(error){report(error)}};
    menu.append(button);
  }
  menu.hidden=false;
  menu.style.left=Math.max(6,Math.min(e.clientX,innerWidth-menu.offsetWidth-6))+'px';
  menu.style.top=Math.max(6,Math.min(e.clientY,innerHeight-menu.offsetHeight-6))+'px';
  menu.querySelector('button')?.focus({preventScroll:true});
}
document.addEventListener('pointerdown',e=>{if(!menu.hidden&&!menu.contains(e.target))closeMenu()},true);
document.addEventListener('keydown',e=>{
  if(menu.hidden)return;
  if(e.key==='Escape'){closeMenu();return}
  if(e.key!=='ArrowDown'&&e.key!=='ArrowUp')return;
  e.preventDefault();
  const buttons=[...menu.querySelectorAll('button')],i=buttons.indexOf(document.activeElement);
  buttons[(i+(e.key==='ArrowDown'?1:buttons.length-1))%buttons.length]?.focus();
});
addEventListener('blur',closeMenu);addEventListener('resize',closeMenu);
function installMenu(pane,spatial){
  const c=pane.canvas;let timer=0,start=null;
  const cancel=()=>{clearTimeout(timer);timer=0;start=null};
  c.addEventListener('contextmenu',e=>{e.preventDefault();cancel();openMenu(e,pane,spatial).catch(report)});
  // Holding still for a moment opens the same menu, for touch screens and trackpads.
  c.addEventListener('pointerdown',e=>{
    cancel();if(e.button!==0)return;
    start=[e.clientX,e.clientY];
    timer=setTimeout(()=>{timer=0;start=null;try{c.releasePointerCapture(e.pointerId)}catch{}pane.path=pane.last=null;pane.endMotion();openMenu(e,pane,spatial).catch(report)},650);
  });
  c.addEventListener('pointermove',e=>{if(start&&Math.hypot(e.clientX-start[0],e.clientY-start[1])>6)cancel()});
  for(const type of ['pointerup','pointercancel','pointerleave','wheel'])c.addEventListener(type,cancel);
  c.addEventListener('wheel',closeMenu);
}
installMenu(tissue,true);installMenu(embedding,false);
// Color key drawn on the plot, so a saved PNG explains itself.
function drawGeneKey(ctx,w,h,spatial){
  if(gene?.native){
    if(!spatial||w<260)return;
    const ink=dark?'#f1f4ef':'#162e36',soft=dark?'#aebbb6':'#526970',width=Math.min(200,w-20),x=w-width-10,height=24+gene.targets.length*18;
    ctx.save();ctx.fillStyle=dark?'rgba(14,21,24,.85)':'rgba(255,255,255,.9)';ctx.fillRect(x,10,width,height);ctx.textBaseline='middle';
    ctx.font='600 12px "Source Sans",sans-serif';ctx.fillStyle=soft;ctx.textAlign='left';ctx.fillText(gene.wide?gene.wideNote:'Molecules in view',x+8,21);
    gene.targets.forEach((name,i)=>{
      const y=39+i*18;ctx.beginPath();ctx.arc(x+13,y,5,0,Math.PI*2);ctx.fillStyle=inkOf(name);ctx.fill();ctx.lineWidth=1;ctx.strokeStyle='#10191d';ctx.stroke();
      ctx.fillStyle=ink;ctx.font='600 13px "Source Sans",sans-serif';ctx.textAlign='left';ctx.fillText(name,x+25,y);
      ctx.fillStyle=soft;ctx.font='12px "Source Sans",sans-serif';ctx.textAlign='right';ctx.fillText(number(gene.inView?.get(name)||0),x+width-8,y);
    });
    ctx.restore();return;
  }
  const view=geneView(spatial);if(!view||w<260)return;
  const ink=dark?'#f1f4ef':'#162e36',soft=dark?'#aebbb6':'#526970',short=v=>Number(v.toPrecision(3)).toLocaleString();
  const note=view!==gene?' · smoothed':'',width=Math.min(190,w-20),x=w-width-10,rows=view.blend?view.displayed.length:1,height=view.blend?20+rows*17:54;
  ctx.save();ctx.fillStyle=dark?'rgba(14,21,24,.82)':'rgba(255,255,255,.88)';ctx.fillRect(x,10,width,height);
  ctx.textBaseline='middle';ctx.textAlign='left';
  if(view.blend){
    ctx.font='600 12px "Source Sans",sans-serif';ctx.fillStyle=soft;ctx.fillText((gene.units||'')+note,x+8,20);
    view.displayed.forEach((m,i)=>{
      const y=37+i*17;ctx.fillStyle=geneColors[m.name]||channels[i];ctx.fillRect(x+8,y-5,10,10);
      ctx.fillStyle=ink;ctx.font='600 12px "Source Sans",sans-serif';ctx.fillText(m.name,x+24,y);
      ctx.fillStyle=soft;ctx.font='12px "Source Sans",sans-serif';ctx.textAlign='right';ctx.fillText('0 – '+short(view.caps[i]),x+width-8,y);ctx.textAlign='left';
    });
  }else{
    ctx.font='600 13px "Source Sans",sans-serif';ctx.fillStyle=ink;ctx.fillText(view.name,x+8,21);
    const bar=width-16;for(let k=0;k<bar;k++){ctx.fillStyle=view.colors[Math.min(127,Math.floor(k*128/bar))];ctx.fillRect(x+8+k,30,1.5,8)}
    ctx.font='12px "Source Sans",sans-serif';ctx.fillStyle=soft;ctx.fillText('0',x+8,50);
    ctx.textAlign='right';ctx.fillText(short(view.caps[0])+' '+(gene.units||'')+note,x+width-8,50);
  }
  ctx.restore();
}
{
  const labels=embedding.overlay;
  embedding.overlay=(ctx,w,h)=>{labels(ctx,w,h);drawGeneKey(ctx,w,h,false)};
}
// Name each tag at the center of its cells in the current tissue region.
{
  const scaleBar=tissue.overlay;
  tissue.overlay=(ctx,w,h)=>{
    if(study&&tagColumn?.categories.length&&!demoActive&&!waitingForRegion){
      if(!tagLabels||tagLabels.column!==tagColumn||tagLabels.region!==regionMask||tagLabels.layer!==layer){
        const sums=tagColumn.categories.map(name=>({name,x:0,y:0,n:0}));
        for(let i=0;i<study.n;i++){
          const k=tagColumn.values[i];if(k<0||(regionMask&&!regionMask[i]))continue;
          const at=layer?.centers?.get(i)||(tissueXY?[tissueXY[2*i],tissueXY[2*i+1]]:null);
          if(!at||!Number.isFinite(at[0])||!Number.isFinite(at[1]))continue;
          sums[k].x+=at[0];sums[k].y+=at[1];sums[k].n++;
        }
        tagLabels={column:tagColumn,region:regionMask,layer,groups:sums.filter(g=>g.n).map(g=>({name:g.name,x:g.x/g.n,y:g.y/g.n}))};
      }
      ctx.save();ctx.font='600 14px "Source Sans",sans-serif';ctx.textAlign='center';ctx.textBaseline='middle';ctx.lineJoin='round';ctx.lineWidth=4;
      for(const g of tagLabels.groups){
        const x=w/2+(g.x-tissue.center[0])*tissue.scale,y=h/2+(g.y-tissue.center[1])*tissue.scale;
        if(x<0||x>w||y<0||y>h)continue;
        ctx.strokeStyle=dark?'#0e1518':'#ffffff';ctx.strokeText(g.name,x,y);ctx.fillStyle=dark?'#f1f4ef':'#162e36';ctx.fillText(g.name,x,y);
      }
      ctx.restore();
    }
    scaleBar(ctx,w,h);drawGeneKey(ctx,w,h,true);
  };
}
function layerSetting(label){return $('layers').querySelector('select[aria-label="'+label+'"]')}
function camera(p){return {center:p.center,zoom:p.scale/p.base}}
async function studyIds(){return study.getIds?study.getIds():Array.from({length:study.n},(_,i)=>String(i+1))}
$('saveView').onclick=async()=>{try{
 const selection=lasso? (await studyIds()).filter((id,i)=>lasso[i]):null;
 const filters=Array.from(rules,([field,r])=>r.set?{field,values:[...r.set].map(i=>r.col.categories[i])}:{field,min:r.min,max:r.max});
 const fingerprint=demoActive?null:await studyFingerprint(study);
 if(pendingMarkers)throw Error('Wait for the expression matrix to finish switching.');
 const view={expressionMatrix,embeddingDotSize:embeddingSize(),markers:markerSet.map(m=>m.name),markerFocus,markerStyle:{...markerSettings(),size:+$('dotSize').value,moleculeColor:pointInk()},fingerprint,pointSource:filePoints()?'file':'indexed',labelMasks:$('labelMasks').checked,companionVersion:companion?.version,transcriptFile:gene?.points?tsvIdentity:null,scope:$('exportScope').value,showMissing:$('showMissing').checked,assignedOnly:$('assignedOnly').checked,format:'tissue-atlas-1',study:study.name,table:study.tableName,n:study.n,color:$('field').value,embedding:$('embedding').value,axes:[+($('axis0')?.value||0),+($('axis1')?.value||1)],region,image,groupField:layerSetting('Group images by')?.value,groupValue:layerSetting('Metadata value')?.value,spatialVisible,opacity,borderWidth,geneName:gene?.name,geneMode:$('geneMode').value,showLabels:$('showLabels').checked,filters,selection,tissue:camera(tissue),embeddingCamera:camera(embedding)};
 saveFile(new Blob([JSON.stringify(view)],{type:'application/json'}),'charu-lab-viewer-view.json')
 }catch(e){report(e)}};
$('restoreView').onclick=()=>$('viewFile').click();
$('viewFile').onchange=async e=>{try{
 const f=e.target.files[0];if(!f)return;
 const v=JSON.parse(await f.text());
 if(v.format!=='tissue-atlas-1'||(!v.fingerprint&&v.study!==study.name)||v.n!==study.n||v.table!==study.tableName)throw Error('Open the study folder and table used for this saved view first.');
 if(v.fingerprint){const f=await studyFingerprint(study);if(f.idHash!==v.fingerprint.idHash||f.rootHash!==v.fingerprint.rootHash)throw Error('This view belongs to a different study revision.')}
 if(v.companionVersion&&v.companionVersion!==companion?.version)throw Error('Attach the original study companion, then reopen this view.');
 if(v.transcriptFile&&v.transcriptFile!==tsvIdentity)throw Error('Attach the original transcript file, then reopen this view.');
 const restoredMatrix=v.expressionMatrix??defaultMatrix();
 if(restoredMatrix&&!(nativeMatrices.includes(restoredMatrix)||(restoredMatrix==='companion'&&companion)))throw Error('The expression matrix in this saved view is unavailable.');
 $('labelMasks').checked=!!v.labelMasks;$('showMissing').checked=!!v.showMissing;$('assignedOnly').checked=!!v.assignedOnly;$('exportScope').value=v.scope||'study';
 $('pointSource').value=v.pointSource||($('pointSource').value);
 $('embeddingDotSize').value=Number.isFinite(v.embeddingDotSize)?v.embeddingDotSize:1;
 $('embeddingDotSize').oninput();
 const restored=new Map();
 for(const r of v.filters){const col=await study.getColumn(r.field);if(r.values){const names=new Set(r.values);restored.set(r.field,{col,set:new Set(col.categories.flatMap((v,i)=>names.has(v)?[i]:[]))})}else restored.set(r.field,{col,min:r.min??-Infinity,max:r.max??Infinity})}
 const selected=v.selection?new Set(v.selection):null;
 const selectedMask=selected?Uint8Array.from(await studyIds(),id=>selected.has(id)):null;
 if(v.region && v.region!==region){const picker=$('layers').querySelector('select');picker.value=v.region;await picker.onchange()}
 const groupField=layerSetting('Group images by'),groupValue=layerSetting('Metadata value');
 if(groupField){groupField.value=v.groupField??'';await groupField.onchange();groupValue.ensureValue?.(v.groupValue);groupValue.value=v.groupValue??'';await groupValue.onchange()}
 const picker=layerSetting('Tissue image');if(picker)picker.restoreType(v.image)
 if(demoActive){spatialVisible=v.spatialVisible!==false;$('layers').querySelector('select').value=spatialVisible?'1':'0'}
 $('opacity').value=Number.isFinite(v.opacity)?Math.round(v.opacity*100):35;$('opacity').oninput();
 $('borderWidth').value=Number.isFinite(v.borderWidth)?v.borderWidth:.45;$('borderWidth').oninput();
 $('showLabels').checked=v.showLabels!==false;
 $('field').value=v.color;$('embedding').value=v.embedding;axes();
 if($('axis0')){$('axis0').value=v.axes[0];$('axis1').value=v.axes[1]}
 rules=restored;lasso=selectedMask;$('filterField').value=restored.keys().next().value||'';
 await Promise.all([setColor(),setEmbedding(),filterEditor()]);
 for(const [pane,c] of [[tissue,v.tissue],[embedding,v.embeddingCamera]])if(c?.center?.length===2&&c.center.every(Number.isFinite)&&c.zoom>0&&Number.isFinite(c.zoom)){pane.center=c.center;pane.scale=pane.base*c.zoom;pane.refresh()}
 pendingMarkers=null;if(expressionMatrix!==restoredMatrix)resetMatrix(restoredMatrix);
 updateMask();notice('');$('geneMode').value=v.geneMode||'';markerSet=[];markerFocus='';applySettings(v.markerStyle);await configureGene();
 if(v.markers?.length){
   if(v.geneMode!=='cells'){$('geneMode').value='cells';await configureGene()}
   for(const [i,name] of v.markers.slice(0,3).entries())await selectMarker(name,i>0);
   markerFocus=v.markerFocus||'';$('geneInput').value=markerFocus||v.markers[0];displayMarkers();
    if(v.geneMode!=='cells'){$('geneMode').value=v.geneMode||'';await configureGene()}
 }
 if(v.geneName&&(!v.markers?.length||v.geneMode==='molecules')){$('geneInput').value=v.geneName;await plotGene()}
 }catch(e){report(e)}finally{e.target.value=''}};
$('applyIds').onclick=async()=>{try{const tokens=$('cellIds').value.split(/\r?\n/).map(v=>v.trim()).filter(Boolean);if(!tokens.length)return;const current=study,ids=await studyIds();if(study!==current)return;
 const wanted=new Set(tokens),found=new Set();lasso=Uint8Array.from(ids,id=>{if(!wanted.has(id))return 0;found.add(id);return 1});updateMask();$('selectionInfo').textContent=number(found.size)+' of '+number(wanted.size)+' requested IDs found.'
 }catch(e){report(e)}};
for(const button of document.querySelectorAll('#compactNav button')){
  button.onclick=()=>{
    document.body.dataset.panel=button.dataset.view;
    for(const item of document.querySelectorAll('#compactNav button'))item.setAttribute('aria-pressed',String(item===button));
  }
}

function resetGene(){
  pendingMarkers=null;nativeMatrices=[];expressionMatrix='';slimMatrix=false;geneJob++;markerSet=[];markerFocus='';applySettings();syncModes('');gene=source=molecules=null;$('pointSummary').textContent='';
  $('geneMode').value='';$('geneInput').value='';$('geneSettings').hidden=true;
  $('moleculeImport').hidden=true;$('moleculeFile').value='';
}
function geneChoices(){
  const names=$('geneMode').value==='cells'?source?.names:(filePoints()?[...filePoints().keys()]:pointProvider()?.targets||[]);
  const query=$('geneInput').value.trim().toLowerCase();
  replace($('geneNames'),(names||[]).filter(n=>n.toLowerCase().includes(query)).slice(0,80).map(n=>option(n)));
}
async function configureGene(){
  const mode=$('geneMode').value,job=++geneJob;gene=null;$('pointSummary').textContent='';
  $('geneLegend').replaceChildren();$('geneLegend').style.color='';$('geneInput').value='';$('geneSettings').hidden=!mode;$('moleculeImport').hidden=mode!=='molecules';$('geneStatus').textContent='';{const own=!!nativePoints&&!companion&&!filePoints();$('moleculeColor').parentElement.hidden=$('assignedOnly').parentElement.hidden=own;$('txOptions').hidden=!own;if(own&&nativePoints.hasPlaces&&$('txPlace').options.length===1){$('txPlaceLabel').hidden=false;for(const [v,t] of [['in','Inside cells'],['Nuclear','Nuclear'],['Cytoplasm','Cytoplasm'],['Membrane','Membrane'],['out','Outside cells']]){const o=document.createElement('option');o.value=v;o.textContent=t;$('txPlace').append(o)}}}
  geneBusy(false);matrixChoices();syncModes(mode);$('plotGene').textContent='Show gene';$('expressionStyle').hidden=$('addMarker').hidden=$('connectCounts').hidden=true;$('markerList').replaceChildren();
  summaries();tissue.refresh();embedding.refresh();if(!mode)return;
  if(mode==='cells'&&!source){
    let next;
    if(demoActive){
      const col=await study.getColumn('Cell type');
      next={names:['Tubular example','Vascular example','Glomerular example'],units:'simulated counts',measured:true,read:async k=>Float64Array.from(col.values,(v,i)=>v===[0,2,3][k]?1+i%(9+k):i%(17+k)===0?1:0)};
    }else{
      const current=study;
      $('geneStatus').textContent='Opening expression matrix…';
      $('geneInput').disabled=$('plotGene').disabled=true;
      next=expressionMatrix==='companion'?companion:await localCountSource(current,await geneSource(current,expressionMatrix));
    }
    if(job!==geneJob)return;source=next;if(next?.indexError)notice(next.indexError+' Using native matrix reads.');
  }
  if(mode==='cells'&&source?.matrix){
    $('companionStatus').textContent=matrixLabel(source.matrix)+(source.hosted?' connected. Gene index verified.':source.indexed?' connected. Local gene index verified.':' connected.');
  }
  if(mode==='cells'&&pendingMarkers&&source){
    const request=pendingMarkers;
    const loaded=[];
    for(const name of request.names){
      const idx=source.names.indexOf(name);
      if(idx>=0)loaded.push(markerData(name,await source.read(idx,undefined,()=>job===geneJob)));
      if(job!==geneJob)return;
    }
    markerSet=loaded;markerFocus=request.focus;pendingMarkers=null;
    $('geneInput').value=markerFocus||loaded[0]?.name||'';
  }
  $('geneStatus').textContent=mode==='cells'?(source?(source.indexed?matrixLabel(source.matrix)+(source.hosted?' · gene index':source.browser?' · gene index in this browser':' · local gene index'):source.browser?matrixLabel(source.matrix)+' · the first gene prepares fast access for this study (one time, kept in this browser)':source.nativePath?'No gene index found for this study. Each new gene scans the whole matrix'+(study.store.remote?', which can take many minutes over the network.':', which takes about a minute.'):('Positive cell values · '+source.units)):'This study needs a counts index.'):(filePoints()?'Choose an imported transcript target.':'No measured transcript coordinates connected. Import a coordinate file under Study files.');
  if(mode==='molecules'&&pointProvider()&&!filePoints())$('geneStatus').textContent=companion?'Choose a target. Indexed coordinates load for the tissue viewport.':'Choose a target. Transcripts are read from this study for the area in view.';
  $('assignedOnly').disabled=!companion||!!filePoints();$('transcriptChoice').hidden=!(companion&&molecules);summaries();
  $('plotGene').disabled=mode==='cells'&&!source;$('geneInput').disabled=$('plotGene').disabled;geneChoices();$('connectCounts').hidden=!(mode==='cells'&&!source);if(mode==='cells'&&markerSet.length)displayMarkers()
}
const styleFields={palette:'colorScale',transform:'intensity',limit:'upperLimit',domain:'geneDomain',match:'geneMatch',smooth:'geneSmooth',under:'geneBackground',normalize:'geneNormalize'};
function markerSettings(){
  return {...Object.fromEntries(Object.entries(styleFields).map(([key,id])=>[key,$(id).value])),fixed:Number($('fixedMax').value),floor:Math.max(0,Number($('geneFloor').value)||0),geneColors:{...geneColors}};
}
function applySettings(saved={}){
  geneColors=Object.assign(Object.create(null),Object.fromEntries(Object.entries(saved.geneColors||{}).filter(([,v])=>typeof v==='string'&&/^#[a-f0-9]{6}$/i.test(v))));
  const defaults={palette:'Viridis',transform:'log',limit:'p99',domain:'each',match:'any',smooth:'auto',under:'grey',normalize:'raw'};
  $('geneFloor').value=saved.floor>0&&Number.isFinite(saved.floor)?saved.floor:0;
  for(const [key,id] of Object.entries(styleFields)){
    const el=$(id);el.value=saved[key]||defaults[key];if(el.selectedIndex<0)el.value=defaults[key];
  }
  $('fixedMax').value=saved.fixed>0&&Number.isFinite(saved.fixed)?saved.fixed:10;
  $('dotSize').value=Number(saved.size)||4;$('dotValue').textContent=$('dotSize').value+' px';
  $('moleculeColor').value=saved.moleculeColor||'#af286a';if($('moleculeColor').selectedIndex<0)$('moleculeColor').selectedIndex=0;
}
// The vector that is drawn for a marker: measured values after the optional minimum and per-cell normalization.
function prepared(m,normalized,floor){
  if(!normalized&&!(floor>0))return m;
  const key=(normalized?'n':'r')+floor;
  if(m.prepKey!==key){
    const out=new Float32Array(m.values.length);
    for(let i=0;i<out.length;i++){
      const v=m.values[i];
      out[i]=!Number.isFinite(v)?NaN:v<floor?0:normalized?(totals[i]>0?v/totals[i]*1e4:0):v;
    }
    m.prepKey=key;m.prep=markerData(m.name,out);
  }
  return m.prep;
}
function markerButton(label,action,pressed){
  const btn=document.createElement('button');btn.textContent=label;btn.onclick=action;
  if(pressed!==undefined)btn.setAttribute('aria-pressed',String(pressed));return btn;
}
function displayMarkers(){
  const settings=markerSettings();
  if(settings.limit==='fixed'&&!(settings.fixed>0&&Number.isFinite(settings.fixed))){
    $('fixedMax').setCustomValidity('Enter a positive upper limit.');$('fixedMax').reportValidity();return;
  }
  $('fixedMax').setCustomValidity('');
  const counts=source?.matrix==='layers/counts';
  $('normalizeLabel').hidden=!(totalsField&&counts);
  const normalized=settings.normalize==='cp10k'&&counts&&!!totalsField;
  if(normalized&&!totals){
    // Per-cell totals load once, then the display is composed again.
    const current=study;
    totalsJob??=current.getColumn(totalsField).then(col=>{if(study===current){totals=col.values;displayMarkers()}}).catch(report);
  }
  const units=normalized&&totals?'per 10k counts':source?.units;
  const base=markerSet.map(m=>prepared(m,normalized&&totals,settings.floor));
  gene=markerSet.length?composeMarkers(base,settings,markerFocus):null;
  if(gene){
    gene.markers=markerSet;gene.units=units;
    if(settings.smooth!=='off'){
      const strong=settings.smooth==='strong',auto=settings.smooth==='auto',um=study.micronsPerUnit??study.store?.display?.micronsPerUnit;
      const span=coords=>{const [a,b,c,d]=extent(coords);return Math.max(c-a,d-b,1e-9)};
      const smoothed=(slot,coords,groups,radius)=>{
        if(!coords)return null;
        return composeMarkers(base.map(m=>{
          const kept=m.smooth?.[slot];
          if(kept&&kept.coords===coords&&kept.radius===radius)return kept.marker;
          const field=smoothField(m.values,coords,radius,groups);
          // Faint tails far from any expressing cell stay grey.
          let peak=0;for(const v of field)if(v>peak)peak=v;
          for(let i=0;i<field.length;i++)if(field[i]<peak*.04)field[i]=Number.isFinite(field[i])?0:NaN;
          const marker=markerData(m.name,field);(m.smooth??={})[slot]={coords,radius,marker};return marker;
        }),settings,markerFocus);
      };
      const views={tissue:smoothed('tissue',tissueXY,regionCodes,tissueXY?(um>0?(strong?30:15)/um:span(tissueXY)/(strong?150:300)):0),
        embedding:smoothed('embedding',xy,null,xy?span(xy)/(strong?110:220):0)};
      if(auto&&study.n<20000)views.embedding=null;
      gene.auto=auto;gene.views=Object.fromEntries(Object.entries(views).filter(([,view])=>view));
    }
  }
  $('smoothNote').hidden=!gene?.views;
  const multi=markerSet.length>1; $('plotGene').textContent=markerSet.length?'Show only this gene':'Show gene';
  const list=$('markerList'),legend=$('geneLegend');
  list.replaceChildren();legend.replaceChildren();
  $('expressionStyle').hidden=!gene;$('addMarker').hidden=!gene;$('addMarker').disabled=markerSet.length>=3;
  $('fixedLabel').hidden=settings.limit!=='fixed';$('domainLabel').hidden=!multi;$('matchLabel').hidden=!gene?.blend;
  $('paletteLabel').hidden=$('colorScale').disabled=!!gene?.blend||!!geneColors[gene?.focus];
  if(multi)list.append(markerButton('Composite',()=>{markerFocus='';displayMarkers()},gene.blend));
  for(const [i,m] of markerSet.entries()){
    const row=document.createElement('div');row.className='marker-chip';row.style.setProperty('--channel',geneColors[m.name]||(multi?channels[i]:ramps[settings.palette].at(-1)));
    const focus=markerButton(m.name,()=>{markerFocus=m.name;displayMarkers()},gene.focus===m.name);
    focus.title='Inspect '+m.name;
    const remove=markerButton('×',()=>{geneJob++;markerSet=markerSet.filter(x=>x!==m);if(markerFocus===m.name)markerFocus='';displayMarkers()});
    remove.setAttribute('aria-label','Remove '+m.name);const ink=geneColors[m.name]||(multi?channels[i]:ramps[settings.palette].at(-1));
    const tint=markerButton('',()=>openGeneColor(m.name,ink));tint.className='gene-color-button';tint.dataset.gene=m.name;
    tint.title='Choose color for '+m.name;tint.setAttribute('aria-label',tint.title);
    const swatch=document.createElement('span');swatch.className='gene-color-swatch';swatch.style.background=ink;tint.append(swatch);
    row.append(focus,tint,remove);list.append(row);
  }
  if(gene){
    const caps=gene.displayed.map((m,i)=>m.name+' '+number(gene.caps[i])).join(' · ');
    if(!gene.blend){
      const bar=document.createElement('div');bar.className='gene-scale';
      bar.style.background='linear-gradient(90deg,'+gene.scale.join(',')+')';legend.append(bar);
    }
    const limits=document.createElement('small');limits.textContent=(gene.blend?'Channel limits · ':'0 → ')+caps+' '+gene.units;
    legend.append(limits);
    const percentile=settings.limit==='p95'||settings.limit==='p99';
    $('geneStatus').textContent=number(gene.rows.length)+(gene.blend?(settings.match==='all'?' cells positive for all markers.':' cells positive for any marker.'):' positive cells.')+' Study-wide.'+(percentile?' Limits use positive cells across the study.':'')+(gene.blend?' Hue mixes marker contributions. Intensity follows the strongest channel.':'');
  }else $('geneStatus').textContent='Choose a gene to display.';
  summaries();tissue.refresh();embedding.refresh();
}
function geneBusy(on){$('geneProgress').hidden=!on;if(on)$('geneBar').removeAttribute('value')}
$('cancelGene').onclick=()=>{geneJob++;geneBusy(false);$('geneStatus').textContent='Cancelled.'};
async function selectMarker(name,append){
  const idx=source?.names.findIndex(n=>n.toLowerCase()===name.toLowerCase());
  if(idx==null||idx<0){$('geneStatus').textContent='Choose a gene from this table.';return}
  const canonical=source.names[idx],existing=markerSet.find(m=>m.name===canonical);
  if(append&&existing){$('geneStatus').textContent=canonical+' is already in the comparison.';return}
  if(append&&markerSet.length>=3){$('geneStatus').textContent='Remove a marker to compare another.';return}
  const job=++geneJob;
  $('geneStatus').textContent='Reading '+canonical+'…';
  let values;geneBusy(!existing);
  try{values=existing?.values||await source.read(idx,p=>{if(job===geneJob){$('geneBar').value=p;$('geneStatus').textContent=(source.preparing?'Preparing fast gene access for this study (one time) · ':'Reading '+canonical+' · ')+p+'%'}},()=>job===geneJob)}
  finally{if(job===geneJob)geneBusy(false)}
  if(job!==geneJob)return;
  const marker=existing||markerData(canonical,values);
  markerSet=append?[...markerSet,marker]:[marker];markerFocus='';
  displayMarkers();
}
for(const id of [...Object.values(styleFields),'fixedMax','geneFloor'])$(id).onchange=()=>{if(markerSet.length&&$('geneMode').value==='cells')displayMarkers()};
$('addMarker').onclick=()=>$('geneMode').value==='molecules'?plotGene(true).catch(quiet):selectMarker($('geneInput').value.trim(),true).catch(quiet);
$('embeddingDotSize').oninput=()=>{
  $('embeddingDotValue').textContent=embeddingSize()+' px';
  embedding.refresh();
};
$('dotSize').oninput=()=>{$('dotValue').textContent=$('dotSize').value+' px';for(const view of [gene,gene?.views?.tissue,gene?.views?.embedding])if(view)view.rasters=null;tissue.refresh();embedding.refresh()};
function pointInk(){return $('moleculeColor').value}
for(const id of [...txIds,'txRim'])$(id).onchange=()=>tissue.refresh();
$('txExport').onclick=()=>{
  const last=gene?.native&&gene.last;if(!last||!nativePoints){$('geneStatus').textContent='Show a target and zoom in to single molecules first.';return}
  const {region:name,b,opt}=last,rows=['target,x,y,compartment,clustered'];
  for(const target of gene.targets)for(const block of nativePoints.blocks(name,b)){
    const all=nativePoints.peek(block,target);if(!all)continue;
    const place=nativePoints.placeOf(all),xy=inPlace(all,opt.place),flags=clustered(xy,+opt.radius,+opt.neighbours);
    // Compartment names are listed only when no compartment filter is active (the filtered list drops them).
    for(let k=0;k<xy.length;k+=2)if(xy[k]>=b[0]&&xy[k]<=b[2]&&xy[k+1]>=b[1]&&xy[k+1]<=b[3])
      rows.push([target,xy[k],xy[k+1],xy===all&&place?(place.names[place.codes[k>>1]]||'outside cells'):opt.place==='all'?'':opt.place,flags[k>>1]].join(','));
  }
  saveFile(new Blob([rows.join('\n')+'\n'],{type:'text/csv'}),'transcripts-'+name.replace(/^cell_boundaries-/,'')+'.csv');
  $('geneStatus').textContent=number(rows.length-1)+' molecules exported.';
};
$('moleculeColor').onchange=()=>{if(gene?.regions)for(const state of gene.regions.values())state.canvas=null;if(gene?.points||gene?.regions)$('geneLegend').style.color=pointInk();tissue.refresh()};
async function plotGene(add=false){
  const name=$('geneInput').value.trim();if($('geneMode').value==='cells')return selectMarker(name,false);
  ++geneJob;
  const previous=gene;gene=null;$('pointSummary').textContent='';$('geneLegend').replaceChildren();summaries();tissue.refresh();embedding.refresh();
  if($('geneMode').value==='molecules'){
    const points=pointProvider(),index=!filePoints()&&points?points.targets.findIndex(t=>t.toLowerCase()===name.toLowerCase()):-1;
    if(index>=0&&points.native){
      const target=points.targets[index],kept=add&&previous?.native?previous.targets.filter(t=>t!==target):[];
      gene={native:true,targets:[...kept,target].slice(-6),regions:new Map(),inView:new Map(),summaries:[]};gene.name=gene.targets.join(' + ');
      showTargets();tissue.refresh();summaries();return
    }
    if(index>=0){
      gene={name:points.targets[index],target:points.native?points.targets[index]:index,regions:new Map()};$('geneLegend').style.color=pointInk();$('geneLegend').textContent='● '+gene.name;
      $('geneStatus').textContent='Measured transcript locations';tissue.refresh();summaries();return
    }
    const fileData=filePoints(),found=fileData?.has(name)?name:[...(fileData?.keys()||[])].find(k=>k.toLowerCase()===name.toLowerCase());
    const coords=fileData?.get(found);
    if(!coords){$('geneStatus').textContent='Load coordinates and choose a gene in the file.';return}
    gene={name:found,points:coords};$('geneLegend').textContent='● '+name;$('geneLegend').style.color=pointInk();const total=[...coords.values()].reduce((n,p)=>n+p.length/2,0);
    $('geneStatus').textContent=number(total)+' measured molecules. All locations stay visible across cell filters.';
  }
  summaries();tissue.refresh();embedding.refresh()
}
function showTargets(){
  const list=$('markerList');list.replaceChildren();$('geneLegend').replaceChildren();
  const native=!!gene?.native;
  $('addMarker').hidden=!native;$('addMarker').disabled=native&&gene.targets.length>=6;$('plotGene').textContent=native?'Show only this gene':'Show gene';
  if(!native)return;
  for(const name of gene.targets){
    const row=document.createElement('div');row.className='marker-chip';row.style.setProperty('--channel',inkOf(name));
    const label=document.createElement('button');label.textContent=name;label.title='Show only '+name;label.onclick=()=>{$('geneInput').value=name;plotGene()};
    const remove=document.createElement('button');remove.textContent='×';remove.setAttribute('aria-label','Remove '+name);
    remove.onclick=()=>{const rest=gene.targets.filter(t=>t!==name);if(!rest.length){gene=null;$('pointSummary').textContent='';showTargets();tissue.refresh();return}
      gene={...gene,targets:rest,name:rest.join(' + '),regions:new Map()};showTargets();tissue.refresh()};
    const tint=document.createElement('input');tint.type='color';tint.value=inkOf(name);tint.title='Colour for '+name;tint.setAttribute('aria-label',tint.title);
    tint.onchange=()=>{targetInk.set(name,tint.value);row.style.setProperty('--channel',tint.value);tissue.refresh()};
    row.append(label,tint,remove);list.append(row);
  }
  $('geneStatus').textContent='Measured transcript locations · up to 6 targets';
}
// Single stray detections are common in imaging transcriptomics and bury the real pattern. A molecule
// counts as clustered when at least two others of the same target lie within about 8 um of it.
function txSettings(){const o=Object.fromEntries(txIds.map(id=>[id.slice(2).toLowerCase(),$(id).value]));o.rim=$('txRim').checked;o.key=JSON.stringify(o);return o}
// Molecules of one list that pass the compartment filter (the list itself when nothing is filtered).
const placeLists=new WeakMap();
function inPlace(xy,choice){
  const place=choice==='all'?null:nativePoints.placeOf(xy);if(!place)return xy;
  let made=placeLists.get(xy);if(!made)placeLists.set(xy,made=new Map());
  if(!made.has(choice)){
    const keep=place.names.map(n=>choice==='in'?n!=='':choice==='out'?n==='':n===choice),out=[];
    for(let k=0;k<place.codes.length;k++)if(keep[place.codes[k]])out.push(xy[2*k],xy[2*k+1]);
    made.set(choice,Float32Array.from(out));
  }
  return made.get(choice);
}
const clusterFlags=new WeakMap();
function clustered(xy,microns=8,need=2){
  const tag=microns+'|'+need,known=clusterFlags.get(xy);
  if(known?.tag===tag)return known.flags;
  const um=study.micronsPerUnit??study.store?.display?.micronsPerUnit,r=um>0?microns/um:microns*7.5,n=xy.length/2,flags=new Uint8Array(n),cells=new Map();
  const cell=(x,y)=>Math.floor(x/r)*73856093^Math.floor(y/r)*19349663;
  for(let k=0;k<n;k++){const key=cell(xy[2*k],xy[2*k+1]);let list=cells.get(key);if(!list)cells.set(key,list=[]);list.push(k)}
  for(let k=0;k<n;k++){
    const x=xy[2*k],y=xy[2*k+1];let near=0;
    search:for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++){
      const list=cells.get(cell(x+dx*r,y+dy*r));if(!list)continue;
      for(const j of list){if(j!==k&&(xy[2*j]-x)**2+(xy[2*j+1]-y)**2<=r*r&&++near>=need)break search}
    }
    flags[k]=near>=need?1:0;
  }
  clusterFlags.set(xy,{tag,flags});return flags;
}
// Molecules of the chosen targets in the area in view, read block by block from the study.
function paintNative(ctx,region,centers,b,s){
  const points=nativePoints,label=region.replace(/^cell_boundaries-/,''),active=gene;
  if(!points.available(region)){active.summaries.push(label+' · no transcripts stored for this region');return}
  if(!points.ready(region)){points.prepare(region).then(()=>tissue.refresh()).catch(report);active.summaries.push(label+' · reading the transcript index…');return}
  const pad=[(b[2]-b[0])*.4,(b[3]-b[1])*.4],blocks=points.blocks(region,[b[0]-pad[0],b[1]-pad[1],b[2]+pad[0],b[3]+pad[1]]);
  if(blocks.length>36){paintCounts(ctx,region,centers,b,s,label);return}
  // Read a margin around the view so short pans need nothing new, nearest blocks first.
  const mx=(b[0]+b[2])/2,my=(b[1]+b[3])/2,far=k=>Math.hypot((k.bounds[0]+k.bounds[2])/2-mx,(k.bounds[1]+k.bounds[3])/2-my);
  blocks.sort((p,q)=>far(p)-far(q));
  const missing=[],lists=[],opt=txSettings();active.last={region,b:[...b],opt};
  for(const name of active.targets){
    let count=0;const parts=[];
    for(const block of blocks){
      const all=points.peek(block,name);
      if(!all){missing.push({block,gene:name});continue}
      const xy=inPlace(all,opt.place);
      parts.push(xy);
      for(let k=0;k<xy.length;k+=2)if(xy[k]>=b[0]&&xy[k]<=b[2]&&xy[k+1]>=b[1]&&xy[k+1]<=b[3])count++;
    }
    active.inView.set(name,(active.inView.get(name)||0)+count);lists.push({name,parts,count});
  }
  points.want(missing);
  const chosen=+$('dotSize').value,diameter=Math.max(1.6,Math.min(chosen,chosen*s/.22));
  const stray=opt.isolated,sig=[active.targets.map(t=>t+inkOf(t)).join(','),points.version,diameter,dark,opt.key].join('|');
  let kept=active.regions.get(region);
  // While the view moves, the last drawing of the molecules is rescaled; it is redrawn at rest.
  if(!kept||kept.sig!==sig||!tissue.moving&&(kept.scale!==s||kept.area[0]>b[0]||kept.area[1]>b[1]||kept.area[2]<b[2]||kept.area[3]<b[3])){
    const area=[b[0]-pad[0],b[1]-pad[1],b[2]+pad[0],b[3]+pad[1]];
    // Rarer targets are drawn last so they are not buried under abundant ones.
    const order=[...lists].sort((p,q)=>q.count-p.count);
    const tint=hex=>'rgba('+[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)).join(',')+',.5)';
    // which: 1 = clustered molecules, 0 = isolated ones, null = all.
    const each=(plot,ink,which)=>{for(const {name,parts} of order){const css=ink||(which===0?tint(inkOf(name)):inkOf(name));
      for(const xy of parts){const flags=which==null?null:clustered(xy,+opt.radius,+opt.neighbours);for(let k=0;k<xy.length;k+=2)if(!flags||flags[k>>1]===which)plot(xy[k],xy[k+1],css)}}};
    const rim=dark?'#05090b':'#10191d',strong=stray==='show'?null:1;
    const dots=opt.style!=='density';
    kept={sig,scale:s,area,
      glow:opt.style!=='dots'?densityRaster(area,s,order,strong,opt):null,
      faint:dots&&stray==='fade'?pointRaster(ctx,area,s,Math.max(1,diameter-2),plot=>each(plot,'',0)):null,
      rim:dots&&opt.rim&&diameter>=3?pointRaster(ctx,area,s,diameter+2,plot=>each(plot,rim,strong)):null,
      dots:dots?pointRaster(ctx,area,s,diameter,plot=>each(plot,'',strong)):null};active.regions.set(region,kept);
  }
  if(kept.glow)ctx.drawImage(kept.glow,kept.area[0],kept.area[1],kept.area[2]-kept.area[0],kept.area[3]-kept.area[1]);
  ctx.save();ctx.globalAlpha=+opt.opacity;
  for(const bitmap of [kept.faint,kept.rim,kept.dots])if(bitmap)ctx.drawImage(bitmap,kept.area[0],kept.area[1],bitmap.width/kept.scale,bitmap.height/kept.scale);
  ctx.restore();
  active.summaries.push(label+' · '+lists.map(l=>l.name+' '+number(l.count)).join(' · ')+' molecules in view'+(missing.length?' · reading '+number(new Set(missing.map(m=>m.block)).size)+' more blocks…':'')+(points.error?' · '+points.error:''));
}
// Smooth density of each target: molecules are binned at 4 screen pixels, blurred, and tinted with the target colour.
function densityRaster(area,s,order,which,opt){
  const step=(+opt.spread||4)/s,power=+opt.cloud||.85,floor=power>=1?.04:power<.6?.2:.1,w=Math.max(1,Math.ceil((area[2]-area[0])/step)),h=Math.max(1,Math.ceil((area[3]-area[1])/step));
  const canvas=document.createElement('canvas');canvas.width=w;canvas.height=h;const brush=canvas.getContext('2d');
  // Clouds of different targets are mixed where they overlap, so one never hides another.
  const red=new Float32Array(w*h),green=new Float32Array(w*h),blue=new Float32Array(w*h),weight=new Float32Array(w*h),clear=new Float32Array(w*h).fill(1);
  for(const {name,parts} of order){
    let bins=new Float32Array(w*h),any=false;
    for(const xy of parts){
      const flags=which==null?null:clustered(xy,+opt.radius,+opt.neighbours);
      for(let k=0;k<xy.length;k+=2){
        if(flags&&!flags[k>>1])continue;
        const i=Math.floor((xy[k]-area[0])/step),j=Math.floor((xy[k+1]-area[1])/step);
        if(i>=0&&i<w&&j>=0&&j<h){bins[j*w+i]++;any=true}
      }
    }
    if(!any)continue;
    for(let pass=0;pass<3;pass++){
      const next=new Float32Array(w*h);
      for(let j=0;j<h;j++)for(let i=0;i<w;i++)next[j*w+i]=(bins[j*w+Math.max(0,i-1)]+2*bins[j*w+i]+bins[j*w+Math.min(w-1,i+1)])/4;
      for(let j=0;j<h;j++)for(let i=0;i<w;i++)bins[j*w+i]=(next[Math.max(0,j-1)*w+i]+2*next[j*w+i]+next[Math.min(h-1,j+1)*w+i])/4;
    }
    const seen=[];for(const v of bins)if(v>.02)seen.push(v);
    seen.sort((p,q)=>p-q);const top=seen[Math.floor(seen.length*.98)]||1;
    const [r,g,b]=[1,3,5].map(i=>parseInt(inkOf(name).slice(i,i+2),16));
    for(let k=0;k<bins.length;k++){
      const t=Math.min(1,bins[k]/top);if(t<floor)continue;
      // Faint where molecules are sparse; the denser target sets the colour where clouds overlap.
      const a=Math.min(.95,power)*Math.pow((t-floor)/(1-floor),.6),m=a*a;
      red[k]+=m*r;green[k]+=m*g;blue[k]+=m*b;weight[k]+=m;clear[k]*=1-a;
    }
  }
  const image=brush.createImageData(w,h);
  for(let k=0;k<weight.length;k++){
    if(!weight[k])continue;
    image.data[4*k]=red[k]/weight[k];image.data[4*k+1]=green[k]/weight[k];image.data[4*k+2]=blue[k]/weight[k];image.data[4*k+3]=255*Math.min(.95,1-clear[k]);
  }
  brush.putImageData(image,0,0);
  return canvas;
}
// Wide views: one dot per cell that holds the target, stronger with more molecules.
const countOrders=new WeakMap();
function paintCounts(ctx,region,centers,b,s,label){
  const active=gene,ready=[],waitingFor=[],absent=[];
  for(const name of active.targets){const values=countsOf(name);values?ready.push({name,values}):values===null?absent.push(name):waitingFor.push(name)}
  const stray=$('txIsolated').value,sig=[region,ready.map(r=>r.name+inkOf(r.name)).join(','),dark,'cells',stray].join('|'),key=[...b,s].join(',');
  let kept=active.regions.get(region);
  if(!kept||kept.sig!==sig||kept.mask!==mask||!tissue.moving&&kept.key!==key){
    const tones=new Map(),shade=(hex,level)=>{const k=hex+level;let css=tones.get(k);if(!css)tones.set(k,css='rgba('+[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)).join(',')+','+[.16,.6,.85,1][level]+')');return css};
    kept={sig,key,mask,b:[...b],s,dots:pointRaster(ctx,b,s,s<.03?1:2,plot=>{
      for(const {name,values} of ready){
        const hex=inkOf(name);let cells=0;
        // Cells holding the target, lowest count first; kept per region so each redraw only places dots.
        countOrders.has(values)||countOrders.set(values,new Map());const orders=countOrders.get(values);
        if(!orders.has(region))orders.set(region,[...centers].filter(([i])=>values[i]>0).sort((p,q)=>values[p[0]]-values[q[0]]));
        const order=orders.get(region);
        for(const [i,[x,y]] of order){const v=values[i];if(!(v>0)||!mask[i]||(v<2&&stray!=='show'))continue;if(x>=b[0]&&x<=b[2]&&y>=b[1]&&y<=b[3]){cells++;plot(x,y,shade(hex,v>=8?3:v>=4?2:v>=2||stray==='show'?1:0))}}
        active.cellsInView??=new Map();active.cellsInView.set(region+name,cells);
      }
    })};active.regions.set(region,kept);
  }
  ctx.drawImage(kept.dots,kept.b[0],kept.b[1],kept.dots.width/kept.s,kept.dots.height/kept.s);
  for(const {name} of ready)active.inView.set(name,(active.inView.get(name)||0)+(active.cellsInView?.get(region+name)||0));
  active.wide=true;
  active.wideNote=stray==='show'?'Cells holding the target':'Cells with 2+ molecules';
  active.summaries.push(label+' · '+active.wideNote.toLowerCase()+' (zoom in for single molecules)'+(waitingFor.length?' · reading counts for '+waitingFor.join(', ')+'…':'')+(absent.length?' · no cell counts for '+absent.join(', '):''));
}
function paintGene(ctx,name,coords,b,s){
  if(!gene)return;
  if(gene.native){if(name)paintNative(ctx,name,coords,b,s);return}
  if(gene.regions){if(name)paintIndexed(ctx,name,b,s);return}
  const view=geneView(name!==null);
  if(view&&layer&&coords===layer.centers&&!overviewNow)return;
  const size=+$('dotSize').value/s;
  const draw=(x,y,ink)=>{if(x>=b[0]&&x<=b[2]&&y>=b[1]&&y<=b[3])ctx.drawImage(dot(ink),x-size/2,y-size/2,size,size)};
  if(gene.points){
    const pts=gene.points.get(name);if(pts)for(let i=0;i<pts.length;i+=2)draw(pts[i],pts[i+1],pointInk());
  }else if(coords){
    view.rasters??=new WeakMap();
    const onEmbedding=name===null;
    const resolution=onEmbedding?embeddingResolution():1;
    const um=study.micronsPerUnit??study.store?.display?.micronsPerUnit,chosen=+$('dotSize').value;
    // At overview a marker dot is no larger than a cell, so positive cells do not hide their neighbours.
    const diameter=onEmbedding?embeddingSize():overviewNow&&um>0?Math.min(chosen,Math.max(2,12/um*s)):chosen;
    const key=[...b,s,name,diameter,resolution].join(','),entry=view.rasters.get(coords);
    let bitmap=entry?.bitmap;
    // While the view moves, the last drawing of the marker is rescaled; it is redrawn at rest.
    if((onEmbedding?embedding:tissue).moving&&entry?.bitmap&&entry.mask===mask&&entry.regionMask===regionMask&&entry.name===name&&view.rows.length>20000){
      ctx.drawImage(entry.bitmap,entry.b[0],entry.b[1],entry.bitmap.width/(entry.s*resolution),entry.bitmap.height/(entry.s*resolution));return;
    }
    if(!entry||entry.key!==key||entry.mask!==mask||entry.regionMask!==regionMask){
      bitmap=pointRaster(ctx,b,s,diameter,plot=>{
        const byRow=coords instanceof Map;
        for(const i of view.rows){
          if(!mask[i]||(name&&coords===tissueXY&&regionMask&&!regionMask[i]))continue;
          const xy=byRow?coords.get(i):null;if(byRow&&!xy)continue;
          const x=byRow?xy[0]:coords[i*2],y=byRow?xy[1]:coords[i*2+1];
          if(!(x>=b[0]&&x<=b[2]&&y>=b[1]&&y<=b[3]))continue;
          plot(x,y,view.colors[view.codes[i]]);
        }
      },onEmbedding?resolution:undefined);view.rasters.set(coords,{key,mask,regionMask,bitmap,b:[...b],s,name})
    }
    ctx.drawImage(bitmap,b[0],b[1],bitmap.width/(s*resolution),bitmap.height/(s*resolution));

  }
}
$('geneMode').onchange=()=>configureGene().catch(report);
$('geneInput').oninput=geneChoices;
$('geneInput').onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();if($('geneMode').value==='cells'&&markerSet.length)selectMarker($('geneInput').value.trim(),true).catch(quiet);else $('plotGene').click()}};
$('plotGene').onclick=()=>plotGene().catch(quiet);
$('moleculeFile').onchange=async e=>{const f=e.target.files[0],current=study;if(!f)return;
  try{const regions=demoActive?[study.name]:(await study.getColumn(study.regionKey)).categories;
    const points=await readMolecules(f,new Set(regions));if(study!==current)return;
    const digest=await crypto.subtle.digest('SHA-256',await f.arrayBuffer());if(study!==current)return;
    tsvIdentity=Array.from(new Uint8Array(digest),v=>v.toString(16).padStart(2,'0')).join('');molecules=points;$('fileFeedback').textContent=number(points.size)+' transcript targets imported.';$('pointSource').value='file';$('transcriptChoice').hidden=!companion;$('assignedOnly').disabled=true;if($('geneMode').value!=='molecules')return;
    geneChoices();$('geneInput').value=points.keys().next().value;await plotGene()
  }catch(error){$('fileFeedback').textContent=error.message;report(error)}
};

$('companionFile').onchange=e=>attachCompanion(e.target.files[0],true);
async function attachCompanion(file,selectMode){
  const current=study,job=++attachmentJob;if(!file)return;
  try{
    const next=await openCompanion(file,current),ids=await current.getIds();if(current!==study||job!==attachmentJob)return;
    hoverIds=ids;
    pendingMarkers=null;resetMatrix('companion');companion?.close();companion=source=next;$('pointSource').value='indexed';$('transcriptChoice').hidden=!molecules;
    $('companionStatus').textContent=number(next.names.length)+' genes · '+number(next.missing)+' cells unavailable · '+number(next.totalPoints)+' molecules';
    if(!$('geneMode').value)$('geneMode').value='cells';
    await configureGene();$('fileFeedback').textContent='Index connected.';notice('');
  }catch(error){if(study===current&&job===attachmentJob){$('fileFeedback').textContent=error.message;report(error)}}
};
$('pointSource').onchange=()=>configureGene().catch(report);
$('assignedOnly').onchange=()=>tissue.refresh();
function paintIndexed(ctx,region,bounds,scale){
  const points=companion,selected=points.blocks(region,bounds),key=[...bounds,scale].join(',');
  const active=gene,filter=$('assignedOnly').checked?mask:null;
  let state=active.regions.get(region);
  if(state?.key!==key||state.filter!==filter){
    state={key,filter,bounds};active.regions.set(region,state);
    const valid=()=>gene===active&&active.regions.get(region)===state;
    points.queryPoints({region,gene:active.target,blocks:selected,bounds,scale,mask:filter}).then(result=>{
      if(valid()&&!result.stale){
        state.result=result;
        if(!result.dense)state.records=new DataView(result.buffer);
        tissue.refresh()
      }
    }).catch(error=>{if(valid()){state.error=error.message;report(error);tissue.refresh()}});
  }
  const result=state.result,tag=region.replace(/^cell_boundaries-/,'');
  if(!result){active.summaries.push(tag+' · '+(state.error||'loading visible coordinates…'));return}
  if(result.dense&&!state.canvas){
          const canvas=document.createElement('canvas'),bins=new Uint32Array(result.buffer);
          canvas.width=result.w;canvas.height=bins.length/result.w;const brush=canvas.getContext('2d'),im=brush.createImageData(canvas.width,canvas.height);
          const rgb=[1,3,5].map(i=>parseInt(pointInk().slice(i,i+2),16));
          for(let i=0;i<bins.length;i++){if(!bins[i])continue;im.data[4*i]=rgb[0];im.data[4*i+1]=rgb[1];im.data[4*i+2]=rgb[2];im.data[4*i+3]=255*Math.min(1,.2+Math.log1p(bins[i])*.13)}
          brush.putImageData(im,0,0);state.canvas=canvas;
        }
  if(state.canvas){
    ctx.save();ctx.imageSmoothingEnabled=false;ctx.drawImage(state.canvas,bounds[0],bounds[1],state.canvas.width*result.step,state.canvas.height*result.step);ctx.restore();
  }else{
    const ink=dot(pointInk()),v=state.records,size=+$('dotSize').value/scale;
    for(let i=0;i<v.byteLength;i+=16)ctx.drawImage(ink,v.getFloat32(i,true)-size/2,v.getFloat32(i+4,true)-size/2,size,size)
  }
  active.summaries.push(tag+' viewport · '+number(result.total)+(result.dense?' molecules, density per 5 px bin':' molecules, one dot each'));
}

function syncModes(mode){for(const b of $('modeButtons').querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.mode===mode))}
for(const b of $('modeButtons').querySelectorAll('button'))b.onclick=async()=>{
  if($('geneMode').value===b.dataset.mode)return;
  const target=gene?.focus;
  $('geneMode').value=b.dataset.mode;await $('geneMode').onchange();
  if(target&&b.dataset.mode==='molecules'&&$('geneMode').value==='molecules'){
    const available=filePoints()?filePoints().has(target):pointProvider()?.targets.includes(target);
    if(available){$('geneInput').value=target;await $('plotGene').onclick()}
  }
};
function showControls(key){
  for(const b of $('controlsNav').querySelectorAll('button'))b.setAttribute('aria-pressed',String(b.dataset.control===key));
  for(const section of document.querySelectorAll('aside [data-section]'))section.hidden=section.dataset.section!==key;
}
for(const b of $('controlsNav').querySelectorAll('button'))b.onclick=()=>showControls(b.dataset.control);
for(const id of ['studyFiles','connectCounts','transcriptFiles'])$(id).onclick=()=>{$('fileFeedback').textContent='';$('filesDialog').showModal()};
$('chooseCompanion').onclick=()=>$('companionFile').click();$('chooseMolecules').onclick=()=>$('moleculeFile').click();$('closeFiles').onclick=()=>$('filesDialog').close();
async function openPublic(url, link) {
  const token = ++opening;
  try {
    const {publicStore} = await import('./reader.js');
    let title = '';
    try { title = displayName(decodeURIComponent(new URL(url).pathname.split('/').filter(Boolean).pop() || '')); } catch {}
    stage(title, 'Connecting to the hosted study…');
    const store = await publicStore(url);
    if (token !== opening) return;
    await loadLocal(store, token);
    if (token !== opening || study?.store !== store) return;
    const address = new URL(location.href);
    address.search = '?study=' + encodeURIComponent(store.url);
    if (location.protocol !== 'file:') history.replaceState(null, '', address);
    if (link) await applyLink(link);
  } catch (error) {
    if (token === opening) {
      $('welcomeOpen').disabled = $('open').disabled = false;
      report(error);
    }
  }
}
const remoteDialog = $('remoteDialog');
const repositoryUrl = $('repositoryUrl');
const remoteStudies = $('remoteStudies');
let catalogRequest;

function clearCatalog(message) {
  catalogRequest?.abort();
  remoteStudies.replaceChildren();
  $('studyCards').replaceChildren();
  remoteStudies.disabled = $('selectRemote').disabled = true;
  remoteStudies.hidden = $('remoteStudiesLabel').hidden = $('selectRemote').hidden = $('remoteSkipped').hidden = true;
  $('remoteStatus').textContent = message;
}

async function browseRepository() {
  clearCatalog('Loading hosted studies…');
  const request = catalogRequest = new AbortController();
  try {
    const url = new URL(repositoryUrl.value.trim());
    if (!['https:', 'http:'].includes(url.protocol) || url.username || url.password)
      throw Error('Enter an HTTP(S) catalog URL.');
    const response = await fetch(url, {signal:request.signal, credentials:'omit', referrerPolicy:'no-referrer'});
    if (!response.ok) throw Error('Catalog returned HTTP ' + response.status + '.');
    const catalog = await response.json();
    if (!Array.isArray(catalog.studies)) throw Error('Expected a catalog with a studies list.');
    const names = [];
    const options = catalog.studies.map(entry => {
      names.push(String(entry.name));
      if (!entry?.name || typeof entry.url !== 'string' || !entry.url.trim()) throw Error('Invalid study entry in catalog.');
      const studyUrl = new URL(entry.url, response.url);
      if (!['https:', 'http:'].includes(studyUrl.protocol) || studyUrl.username || studyUrl.password || studyUrl.search || studyUrl.hash)
        throw Error('Invalid study URL in catalog.');
      return option(studyUrl.href, entry.name);
    });
    if (request.signal.aborted) return;
    // Every study found in the repository is offered in one list, read fresh each time.
    options.forEach((item, i) => {
      const known = studyInfo[names[i]];
      item.textContent = known ? known[0] + ' · ' + names[i] : names[i];
      if (known) item.title = known[1];
    });
    remoteStudies.replaceChildren(...options);
    remoteStudies.disabled = $('selectRemote').disabled = !options.length;
    remoteStudies.hidden = $('remoteStudiesLabel').hidden = $('selectRemote').hidden = !options.length;
    const skipped = Array.isArray(catalog.skipped) ? catalog.skipped.filter(entry => entry?.name) : [];
    $('remoteSkipped').hidden = !skipped.length;
    $('remoteSkipped').querySelector('summary').textContent = skipped.length + (skipped.length === 1 ? ' folder is' : ' folders are') + ' not listed';
    $('remoteSkipped').querySelector('ul').replaceChildren(...skipped.map(entry => {
      const line = document.createElement('li'), name = document.createElement('strong');
      name.textContent = String(entry.name); line.append(name, ' — ' + String(entry.reason || 'cannot be opened'));
      return line;
    }));
    $('remoteStatus').textContent = options.length ? options.length + (options.length === 1 ? ' study' : ' studies') + ' available. Choose one to open.' : 'This repository contains no studies.';
  } catch (error) {
    if (!request.signal.aborted) $('remoteStatus').textContent = 'Could not load the catalog. ' + error.message;
  }
}

const defaultCatalog = repositoryUrl.dataset.catalog ?? './studies/catalog.json';
if (defaultCatalog && ['http:', 'https:'].includes(location.protocol))
  repositoryUrl.value = new URL(defaultCatalog, document.baseURI).href;
$('welcomeStudy').onclick = $('openPublic').onclick = () => {
  remoteDialog.showModal();
  if (repositoryUrl.value) void browseRepository();
  else clearCatalog('Enter the catalog address supplied by your study host.');
};
$('repositoryForm').onsubmit = event => { event.preventDefault(); void browseRepository(); };
repositoryUrl.oninput = () => clearCatalog('Choose Browse to load this catalog.');
$('cancelRemote').onclick = () => remoteDialog.close();
remoteDialog.onclose = () => catalogRequest?.abort();
$('selectRemote').onclick = () => {
  const url = remoteStudies.value;
  if (url) { remoteDialog.close(); void openPublic(url); }
};
const sharedStudy = new URLSearchParams(location.search).get('study');
if (sharedStudy) void openPublic(sharedStudy, new URLSearchParams(location.hash.slice(1)));
$('cancelOpening').onclick = () => { opening++; openingStatus(null); $('welcomeOpen').disabled = $('open').disabled = false; };

// A shared link carries the visible state in its fragment; the study itself stays in ?study=.
function linkState() {
  const state = new URLSearchParams();
  const set = (key, value) => { if (value) state.set(key, value); };
  set('color', $('field').value); set('embedding', $('embedding').value);
  set('region', region === ALL_LAYERS ? 'all' : region);
  set('groupField', layerSetting('Group images by')?.value); set('groupValue', layerSetting('Metadata value')?.value);
  if ($('geneMode').value === 'cells' && markerSet.length) { set('genes', markerSet.map(m => m.name).join(',')); set('matrix', expressionMatrix); }
  return state.toString();
}
$('copyLink').onclick = async () => {
  const address = new URL(location.href);
  address.search = '?study=' + encodeURIComponent(study.store.url); address.hash = linkState();
  try { await navigator.clipboard.writeText(address.href); $('copyLink').textContent = 'Link copied'; }
  catch { notice(address.href); $('copyLink').textContent = 'Copy the link shown above'; }
  setTimeout(() => { $('copyLink').textContent = 'Copy link to this view'; }, 2500);
};
async function applyLink(view) {
  try {
    if (view.has('color') && study.fields.includes(view.get('color'))) { $('field').value = view.get('color'); await setColor(); }
    if (study.embeddings.includes(view.get('embedding'))) { $('embedding').value = view.get('embedding'); axes(); await setEmbedding(); }
    const picker = layerSetting('Tissue region'), wanted = view.get('region') === 'all' ? ALL_LAYERS : view.get('region');
    if (picker && wanted && wanted !== region && [...picker.options].some(o => o.value === wanted)) { picker.value = wanted; await picker.onchange(); }
    const groupField = layerSetting('Group images by'), groupValue = layerSetting('Metadata value');
    if (groupField && view.get('groupField') && [...groupField.options].some(o => o.value === view.get('groupField'))) {
      groupField.value = view.get('groupField'); await groupField.onchange();
      groupValue.ensureValue?.(view.get('groupValue')); groupValue.value = view.get('groupValue') ?? ''; await groupValue.onchange();
    }
    const genes = (view.get('genes') || '').split(',').filter(Boolean).slice(0, 3);
    if (genes.length) {
      const matrix = view.get('matrix');
      if (matrix && matrix !== expressionMatrix && nativeMatrices.includes(matrix)) resetMatrix(matrix);
      if ($('geneMode').value !== 'cells' || !source) { $('geneMode').value = 'cells'; await configureGene(); }
      for (const [i, name] of genes.entries()) await selectMarker(name, i > 0);
      showControls('markers');
    }
  } catch (error) { quiet(error); }
}

// Draggable dividers between the controls, tissue and embedding panes; the layout is remembered.
{
  const root=document.documentElement,grid=document.querySelector('.viewgrid');
  const saved=(()=>{try{return JSON.parse(localStorage.getItem('charu-panes')||'{}')}catch{return {}}})();
  const keep=()=>{try{localStorage.setItem('charu-panes',JSON.stringify(saved))}catch{}};
  const apply=()=>{
    saved.side?root.style.setProperty('--side',saved.side+'px'):root.style.removeProperty('--side');
    for(const [name,share] of [['--left',saved.split],['--right',1-saved.split]])saved.split?grid.style.setProperty(name,share+'fr'):grid.style.removeProperty(name);
  };
  const set={
    side:x=>{const box=document.querySelector('.workspace').getBoundingClientRect();saved.side=Math.round(Math.max(180,Math.min(box.width*.5,x-box.left-6)))},
    split:x=>{const box=grid.getBoundingClientRect();saved.split=+Math.max(.15,Math.min(.85,(x-box.left)/box.width)).toFixed(3)}
  };
  for(const [id,key] of [['splitSide','side'],['splitViews','split']]){
    const bar=$(id);
    bar.onpointerdown=e=>{
      e.preventDefault();bar.setPointerCapture(e.pointerId);bar.classList.add('dragging');document.body.classList.add('resizing');
      bar.onpointermove=m=>{set[key](m.clientX);apply()};
      bar.onpointerup=bar.onpointercancel=()=>{bar.onpointermove=null;bar.classList.remove('dragging');document.body.classList.remove('resizing');keep()};
    };
    bar.ondblclick=()=>{delete saved[key];apply();keep()};
    bar.onkeydown=e=>{
      const step={ArrowLeft:-24,ArrowRight:24}[e.key];if(!step)return;
      e.preventDefault();const box=bar.getBoundingClientRect();set[key](box.left+box.width/2+step);apply();keep();
    };
  }
  apply();
}
