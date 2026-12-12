import {contains,pointRaster} from './plots.js';
import {runJob,pool} from './workers.js';
import { readShapes, polygonRings } from './shape-reader.js';

const emptyBounds = () => [Infinity, Infinity, -Infinity, -Infinity];
function expand(box, x, y) {
  if (x < box[0]) box[0] = x;
  if (y < box[1]) box[1] = y;
  if (x > box[2]) box[2] = x;
  if (y > box[3]) box[3] = y;
}
export const ALL_LAYERS='__atlas_all__';
export function boundsOf(boxes){
  const b=emptyBounds();
  for(const box of boxes){expand(b,box[0],box[1]);expand(b,box[2],box[3])}
  return b;
}
function overlap(a,b) {
  return a[0] <= b[2] && a[1] <= b[3] && a[2] >= b[0] && a[3] >= b[1];
}
const axes = t => t?.axes.map(a => a.name);
function applyTransform(t, point, defaultAxes) {
  if (t.type === 'sequence') return t.transformations.reduce((p,v) => applyTransform(v,p,defaultAxes),point);
  const input = axes(t.input) || defaultAxes, output = axes(t.output) || input;
  const v = input.map(k => point[k] ?? 0);
  if (t.type === 'identity') return point;
  const result = {};
  output.forEach((k,i) => {
    switch (t.type) {
      case 'affine': { const row = t.affine[i]; result[k] = row.at(-1) + v.reduce((n,x,j) => n+x*row[j],0); break; }
      case 'scale': result[k] = (point[k] ?? 0) * t.scale[i]; break;
      case 'translation': result[k] = (point[k] ?? 0) + t.translation[i]; break;
      default: throw Error('Unsupported coordinate transformation: ' + t.type);
    }
  });
  return result;
}
function matrixFor(fn) {
  const o = fn({x:0,y:0}), x = fn({x:1,y:0}), y = fn({x:0,y:1});
  return [x.x-o.x,x.y-o.y,y.x-o.x,y.y-o.y,o.x,o.y];
}
function transform(m,x,y) { return [m[0]*x + m[2]*y + m[4],m[1]*x+m[3]*y+m[5]]; }
function invert(m) {
  const det = m[0]*m[3] - m[1]*m[2];
  if (!det) throw Error('Singular image registration.');
  return [m[3]/det,-m[1]/det,-m[2]/det,m[0]/det,(m[2]*m[5]-m[3]*m[4])/det,(m[1]*m[4]-m[0]*m[5])/det];
}
function registration(scale, dataset, shapeTransforms) {
  const direct = scale.coordinateTransformations || [];
  const shared = shapeTransforms.find(s => direct.some(i => i.output?.name === s.output?.name));
  if (!shared) return null;
  const t = direct.find(i => i.output?.name === shared.output?.name), inverse = invert(matrixFor(p => applyTransform(shared,p,['x','y'])));
  return matrixFor(p => {
    const names = scale.axes.map(a => a.name || a);
    const level = (dataset.coordinateTransformations || []).reduce((p,v) => applyTransform(v,p,names),p);
    const q = applyTransform(t, level, names);
    const [x,y] = transform(inverse,q.x,q.y); return {x,y};
  });
}
const imageMetaCache = new WeakMap();
async function allImageMeta(store,group) {
  const names = await store.list(group).catch(() => []);
  const result = [];
  for (let i=0; i<names.length; i+=12) {
    const batch = await Promise.all(names.slice(i,i+12).map(async name => {
      const meta = await store.meta(group+'/'+name);
      const attrs = meta.attributes || {};
      return { name, scale: (attrs.ome || attrs).multiscales?.[0], channels: (attrs.ome || attrs).omero?.channels || [] };
    }));
    result.push(...batch);
  }
  return result;
}
async function registeredImages(store, transforms, group='images') {
  if (!imageMetaCache.has(store)) imageMetaCache.set(store,new Map());
  const cache=imageMetaCache.get(store);if(!cache.has(group))cache.set(group,allImageMeta(store,group));
  const result = [];
  for (const {name,scale,channels} of await cache.get(group)) {
    if (!scale?.datasets?.length) continue;
    const levels = [];
    for (const d of scale.datasets) {
      const matrix = registration(scale,d,transforms);
      if (!matrix) continue;
      const path = group+'/'+name+'/'+d.path, meta = await store.meta(path);
      const dims = scale.axes.map(a => a.name || a), width = meta.shape[dims.indexOf('x')], height = meta.shape[dims.indexOf('y')];
      if (!width || !height || dims.some((a,i) => !['c','y','x'].includes(a) && meta.shape[i]>1)) continue;
      levels.push({path,meta,dims,width,height,matrix,channels,label:group==='labels'});
    }
    if (!levels.length) continue;
    const level = levels[0], bounds=emptyBounds();
    for(const x of [0,level.width]) for(const y of [0,level.height]) expand(bounds,...transform(level.matrix,x,y));
    for(const preview of [...(store.display?.previews?.[group+'/'+name]||[])].reverse()){
      const sx=level.width/preview.width,sy=level.height/preview.height,[a,b,c,d,e,f]=level.matrix;
      levels.push({...level,path:preview.path,preview:true,width:preview.width,height:preview.height,matrix:[a*sx,b*sx,c*sy,d*sy,e,f]})
    }
    result.push({name,bounds,levels,types:imageTypes(name,channels,level)});
  }
  return result;
}
export const COMBINE='Morphology · Combine channels';
// A channel choice is one index, null (stored RGB), or a list of {c, hex} to overlay.
const channelKey=channel=>Array.isArray(channel)?'mix:'+channel.map(m=>m.c+m.hex).join('+'):channel??'rgb';
export function imageTypes(name,channels,level){
  if(/(?:^|[_ -])(?:h&e|he|h_and_e)(?:$|[_ -])/i.test(name))return {'H&E':null};
  const types={'Morphology':null};
  const count=level.meta.shape[level.dims.indexOf('c')]||1;
  for(let i=0;i<Math.min(channels.length,count);i++){
    const label=String(channels[i]?.label??'').trim();
    if(label&&!/^(?:channel[ _-]*)?\d+$|^(?:r|g|b|red|green|blue)$/i.test(label))types['Morphology · '+label]=i;
  }
  // Two or more named channels can be overlaid, each in its own colour.
  if(Object.keys(types).length>2)types[COMBINE]='mix';
  return types;
}
function imageWindow(level, channel) {
  const limits=level.channels[channel]?.window;
  if(limits && Number.isFinite(limits.start) && limits.end>limits.start) return [limits.start,limits.end];
  switch (level.meta.data_type) {
    case 'uint16': return [0,65535];
    case 'int16': return [-32768,32767];
    case 'float32': case 'float64': return [0,1];
    default: return [0,255];
  }
}
// Large image blocks are decoded in background workers, once per block, and reduced renders are
// remembered in the browser so a region already visited draws at once.
const workerTypes=new Set(['uint8','int8','uint16','int16','uint32','int32','float32','float64']);
function fastLevel(level){
  if(level.fast!==undefined)return level.fast;
  const m=level.meta,dims=level.dims.join(','),chunks=m.chunk_grid?.configuration?.chunk_shape,ci=level.dims.indexOf('c');
  level.fast=!level.preview&&(dims==='c,y,x'||dims==='y,x')&&workerTypes.has(m.data_type)&&!!chunks
    &&m.codecs.every(c=>['bytes','zstd','gzip','zlib'].includes(c.name))&&(ci<0||chunks[ci]===m.shape[ci])
    &&chunks[level.dims.indexOf('x')]<=8192&&chunks[level.dims.indexOf('y')]<=8192;
  return level.fast;
}
let tileDb;
function tileStore(mode){
  tileDb??=new Promise(resolve=>{
    try{const open=indexedDB.open('charu-image-tiles',1);
      open.onupgradeneeded=()=>open.result.createObjectStore('tiles');
      open.onsuccess=()=>resolve(open.result);open.onerror=open.onblocked=()=>resolve(null);
    }catch{resolve(null)}
  });
  return tileDb.then(db=>db?db.transaction('tiles',mode).objectStore('tiles'):null).catch(()=>null);
}
const savedTile=key=>tileStore('readonly').then(s=>s?new Promise(r=>{const q=s.get(key);q.onsuccess=()=>r(q.result||null);q.onerror=()=>r(null)}):null).catch(()=>null);
const saveTile=(key,blob)=>tileStore('readwrite').then(s=>{s?.put(blob,key)}).catch(()=>{});
const autoWindows=new WeakMap();
async function fastCanvas(store,level,tile,reduction,channel){
  const {dims,meta}=level,chunks=meta.chunk_grid.configuration.chunk_shape,xi=dims.indexOf('x'),yi=dims.indexOf('y'),ci=dims.indexOf('c');
  const coord=dims.map(d=>d==='x'?tile.x/chunks[xi]:d==='y'?tile.y/chunks[yi]:0);
  const sep=meta.chunk_key_encoding.configuration?.separator||'/';
  const path=level.path+'/'+(meta.chunk_key_encoding.name==='default'?['c',...coord]:coord).join(sep);
  const file=await store.file(path);
  if(!file){const blank=document.createElement('canvas');blank.width=blank.height=1;return blank}
  const keep=reduction>=4;
  const id=[store.url||'local:'+store.name,path,file.size??'',meta.shape.join('x'),reduction,channelKey(channel)].join('|');
  if(keep){const blob=await savedTile(id);if(blob)try{return await createImageBitmap(blob)}catch{}}
  const planes=ci<0?1:meta.shape[ci],mix=Array.isArray(channel)?channel.filter(m=>m.c<planes):null,list=level.label?[]:mix?mix.map(m=>m.c):channel!=null?[channel]:Array.from({length:Math.min(3,planes)},(_,i)=>i);
  const stated=c=>{const w=level.channels[c]?.window;return w&&Number.isFinite(w.start)&&w.end>w.start?[w.start,w.end]:meta.data_type==='uint8'?[0,255]:null};
  let windows=Object.fromEntries(list.map(c=>[c,stated(c)]).filter(([,w])=>w)),release=null,slot='';
  if(list.some(c=>!windows[c])){
    // The first block sets the display range for a channel so neighbouring fields match.
    if(!autoWindows.has(store))autoWindows.set(store,new Map());
    const shared=autoWindows.get(store);slot=meta.data_type+':'+[...list].sort().join(',');
    if(shared.has(slot))windows={...(await shared.get(slot)||{}),...windows};
    else shared.set(slot,new Promise(r=>release=r));
  }
  try{
    const buffer=await file.arrayBuffer();
    const result=await runJob({buffer,codecs:meta.codecs,dtype:meta.data_type,width:chunks[xi],height:chunks[yi],validWidth:tile.width,validHeight:tile.height,planes,channel:mix?null:channel,mix,label:level.label,reduction,windows,keep},[buffer]);
    release?.(result.windows);
    if(result.blob)saveTile(id,result.blob);
    return result.bitmap;
  }catch(error){
    if(release){autoWindows.get(store).delete(slot);release(null)}
    throw error;
  }
}
async function imageCanvas(store,level,tile,reduction,channel) {
  if(Array.isArray(channel))channel=channel[0]?.c??0;
  if(level.preview){
    const file=await store.file(level.path);if(!file)throw Error('Missing image preview: '+level.path);
    return createImageBitmap(file);
  }
  const {dims,meta}=level, {x,y,width,height}=tile, ci=dims.indexOf('c');
  const origin=dims.map(d=>d==='x'?x:d==='y'?y:d==='c'?(channel??0):0);
  const shape=dims.map((d,i)=>d==='x'?width:d==='y'?height:d==='c'&&channel==null?Math.min(meta.shape[i],3):1);
  const {data}=await store.window(level.path,origin,shape);
  const canvas=document.createElement('canvas'); canvas.width=Math.ceil(width/reduction); canvas.height=Math.ceil(height/reduction);
  const ctx=canvas.getContext('2d'), pixels=ctx.createImageData(canvas.width,canvas.height);
  const stride=i=>shape.slice(i+1).reduce((p,n)=>p*n,1);
  const sx=stride(dims.indexOf('x')), sy=stride(dims.indexOf('y'));
  const sc=ci<0 ? 0 : stride(ci), channels=ci<0 ? 1 : shape[ci];
  const ranges=Array.from({length:channels},(_,i)=>imageWindow(level,channel??i));
  for(let j=0;j<canvas.height;j++) for(let i=0;i<canvas.width;i++) {
    const pixel=4*(j*canvas.width+i);
    if(level.label){
      const id=Number(data[j*reduction*sy+i*reduction*sx]);
      pixels.data[pixel]=id*37%211+44;pixels.data[pixel+1]=id*67%211+44;pixels.data[pixel+2]=id*97%211+44;pixels.data[pixel+3]=id?130:0;continue
    }
    for(let k=0;k<3;k++) {
      const c=channels===1?0:k;
      if(c>=channels) continue;
      const v=Number(data[j*reduction*sy+i*reduction*sx+c*sc]), [min,max]=ranges[c];
      pixels.data[pixel+k]=255*(v-min)/(max-min);
    }
    pixels.data[pixel+3]=255;
  }
  ctx.putImageData(pixels,0,0);
  return canvas;
}
function visibleTiles(level,viewport,reduction=1) {
  if(level.preview)return [{x:0,y:0,width:level.width,height:level.height,key:level.path}];
  const inverse=invert(level.matrix), box=emptyBounds();
  for(const x of [viewport[0],viewport[2]]) for(const y of [viewport[1],viewport[3]]) expand(box,...transform(inverse,x,y));
  const chunks=level.meta.chunk_grid.configuration.chunk_shape;
  const side=fastLevel(level)&&!pool.broken?8192:2048;
  const w=Math.min(side,chunks[level.dims.indexOf('x')]), h=Math.min(side,chunks[level.dims.indexOf('y')]);
  const x0=Math.max(0,Math.floor(box[0]/w)*w), y0=Math.max(0,Math.floor(box[1]/h)*h);
  const x1=Math.min(level.width,box[2]), y1=Math.min(level.height,box[3]);
  // Blocks decoded in workers are reduced to the screen's resolution, so the limit counts drawn pixels.
  const quick=fastLevel(level)&&!pool.broken;
  if(!quick&&Math.max(0,x1-x0)*Math.max(0,y1-y0)>32_000_000) return null;
  const tiles=[];
  for(let y=y0;y<y1;y+=h) for(let x=x0;x<x1;x+=w)
    tiles.push({x,y,width:Math.min(w,level.width-x),height:Math.min(h,level.height-y),key:level.path+'/'+x+','+y});
  if(quick&&tiles.reduce((sum,t)=>sum+t.width*t.height,0)/reduction**2>70_000_000)return null;
  return tiles;
}
function valueAt(col,i) {
  return col.categories ? col.categories[col.values[i]] : col.values[i];
}
function shapeJoin(regions,ids,region) {
  const rowById = new Map();
  for (let i=0;i<regions.values.length;i++) {
    if (String(valueAt(regions,i)) !== region) continue;
    const id = valueAt(ids,i); if (id == null) continue;
    const key = String(id);
    rowById.set(key,rowById.has(key) ? -1 : i);
  }
  return rowById;
}
function trace(ctx,rings) {
  for (const ring of rings) {
    ctx.moveTo(ring[0],ring[1]);
    for(let j=2;j<ring.length;j+=2) ctx.lineTo(ring[j],ring[j+1]);
    ctx.closePath();
  }
}
const tissueCaches=new WeakMap();
export function loadTissue(study, region) {
  if(!tissueCaches.has(study))tissueCaches.set(study,new Map());
  const cache=tissueCaches.get(study);
  const promise=cache.get(region) || readTissue(study,region).catch(e=>{if(cache.get(region)===promise)cache.delete(region);throw e});
  cache.delete(region);cache.set(region,promise);
  if(cache.size>2)cache.delete(cache.keys().next().value);
  return promise;
}
async function readTissue(study, region) {
  const store=study.store, path='shapes/'+region;
  const [meta,bytes,ids,regions] = await Promise.all([store.meta(path),store.bytes(path+'/shapes.parquet'),study.getColumn(study.instanceKey),study.getColumn(study.regionKey)]);
  const rowById=shapeJoin(regions,ids,region);
  const bounds=emptyBounds(), features=[], centers=new Map();
  const records=readShapes(bytes);
  for(let i=0;i<records.length;i++) {
    if (i && !(i%4096)) await new Promise(resolve=>setTimeout(resolve,0));
    const rec=records[i], rings=polygonRings(rec.geometry);
    if (!rings.length) continue;
    const b=emptyBounds(); for(const ring of rings) for(let j=0;j<ring.length;j+=2) expand(b,ring[j],ring[j+1]);
    expand(bounds,b[0],b[1]); expand(bounds,b[2],b[3]);
    const row=rowById.get(rec.id) ?? -1;
    if(row>=0) centers.set(row,[(b[0]+b[2])/2,(b[1]+b[3])/2]);
    features.push({row,rings,bounds:b});
  }
  if (!features.length) throw Error('This region has no polygon boundaries.');
  // Typical outline width, used to switch to dots while cells are only a few pixels wide.
  const widths=[];for(let i=0;i<features.length;i+=Math.max(1,Math.floor(features.length/2000))){const b=features[i].bounds;widths.push(Math.max(b[2]-b[0],b[3]-b[1]))}
  widths.sort((p,q)=>p-q);const cellSize=widths[widths.length>>1]||1;
  const missingRows=[];
  for(let i=0;i<regions.values.length;i++)if(valueAt(regions,i)===region&&!centers.has(i))missingRows.push(i);
  const fallbackCenters=new Map();
  if(study.spatial)for(const row of missingRows)fallbackCenters.set(row,[study.spatial[2*row],study.spatial[2*row+1]]);
  // Index polygon bounds in region-native space once. Broad views keep source draw order.
  const grid=new Map(),step=Math.max(bounds[2]-bounds[0],bounds[3]-bounds[1],1)/64;
  function gridBox(b){
    return [Math.max(0,Math.floor((b[0]-bounds[0])/step)),Math.max(0,Math.floor((b[1]-bounds[1])/step)),
      Math.min(64,Math.floor((b[2]-bounds[0])/step)),Math.min(64,Math.floor((b[3]-bounds[1])/step))];
  }
  for(let i=0;i<features.length;i++){
    const [x0,y0,x1,y1]=gridBox(features[i].bounds);
    for(let y=y0;y<=y1;y++)for(let x=x0;x<=x1;x++){const k=x+65*y;if(!grid.has(k))grid.set(k,[]);grid.get(k).push(i)}
  }
  function visibleFeatures(viewport){
    const [x0,y0,x1,y1]=gridBox(viewport);
    if((x1-x0+1)*(y1-y0+1)>1500)return features.filter(f=>overlap(viewport,f.bounds));
    const ids=new Set();
    for(let y=y0;y<=y1;y++)for(let x=x0;x<=x1;x++)for(const i of grid.get(x+65*y)||[])ids.add(i);
    return [...ids].sort((a,b)=>a-b).map(i=>features[i]).filter(f=>overlap(viewport,f.bounds));
  }
  const images = await registeredImages(store,meta.attributes.coordinateTransformations || []);
  let labels=null,labelPromise;
  const tiles=new Map();
  const latest=new Map();
  let tileBytes=0, pending=0, waitingTiles=0, imageError='',lastImage='';
  let pickable=[],pickCamera='';
  const keep=new Set();
  let borderCanvas=null,borderKey='',overviewBitmap,overviewKey,overviewMask,overviewColor;
  let wideBitmap=null,wideScale=1,wideMask,wideColor;
  let job=null,exactKey='',exactMask;const spare=[];
  let widePending=false;
  let fillCanvas=null,fillCamera='',fillMask,fillColor,fillOpacity;
  function drawImage(ctx,selected,viewport,zoom,invalidate,channel) {
    if(lastImage!==selected.name){imageError='';lastImage=selected.name;}
    const level=[...selected.levels].reverse().find(l=>Math.hypot(l.matrix[0],l.matrix[1])*zoom<=1.5) || selected.levels[0];
    const pixelScale=Math.hypot(level.matrix[0],level.matrix[1])*zoom;
    const reduction=2**Math.min(6,Math.max(0,Math.floor(-Math.log2(pixelScale*2))));
    const visible=visibleTiles(level,viewport,reduction);
    if(!visible){imageError='Zoom in to view this image at its stored resolution.';return;}
    imageError='';
    ctx.save();ctx.transform(...level.matrix);
    // Tiles nearest the middle of the view load first.
    const [mx,my]=transform(invert(level.matrix),(viewport[0]+viewport[2])/2,(viewport[1]+viewport[3])/2);
    const far=t=>Math.hypot(t.x+t.width/2-mx,t.y+t.height/2-my);
    visible.sort((a,b)=>far(a)-far(b));
    const fast=fastLevel(level)&&!pool.broken,limit=fast?pool.limit+1:3;
    for(const tile of visible) {
      const base=tile.key+':'+channelKey(channel),key=tile.key+':'+reduction+':'+channelKey(channel), existing=tiles.get(key); keep.add(key);
      if(existing?.canvas)ctx.drawImage(existing.canvas,tile.x,tile.y,tile.width,tile.height);
      else{
        // Until the wanted resolution arrives, show what is already decoded for this tile.
        const standIn=latest.get(base);if(standIn)ctx.drawImage(standIn,tile.x,tile.y,tile.width,tile.height);
        if(existing?.error)imageError=existing.error;
        else if(!existing)waitingTiles++;
        if(!existing && pending<limit) {
          const entry={};tiles.set(key,entry);pending++;waitingTiles--;
          (fast?fastCanvas(store,level,tile,reduction,channel).catch(()=>imageCanvas(store,level,tile,reduction,channel)):imageCanvas(store,level,tile,reduction,channel))
            .then(c=>{entry.canvas=c;tileBytes+=c.width*c.height*4;if(reduction>=2||!latest.has(base))latest.set(base,c);})
            .catch(e=>{entry.error=e.message;}).finally(()=>{pending--;invalidate?.();});
        }
      }
    }
    ctx.restore();
  }
  function draw(ctx,options,invalidate) {
    const {bounds:viewport,visible,color,image,zoom}=options;
    keep.clear();imageError='';waitingTiles=0;
    const selected=image===ALL_LAYERS?images:images.filter(im=>(image instanceof Map||image instanceof Set)?image.has(im.name):im.name===image);
    if(image instanceof Set)selected.sort((a,b)=>Number(/^he_/i.test(b.name))-Number(/^he_/i.test(a.name)));
    for(const im of selected)if(overlap(im.bounds,viewport))drawImage(ctx,im,viewport,zoom,invalidate,image instanceof Map?image.get(im.name):null);
    if(options.showLabels){
      if(!labelPromise)labelPromise=registeredImages(store,meta.attributes.coordinateTransformations||[],'labels')
        .then(result=>{labels=result;invalidate?.()}).catch(e=>{imageError=e.message;invalidate?.()});
      for(const im of labels||[])if(overlap(im.bounds,viewport))drawImage(ctx,im,viewport,zoom,invalidate,null);
    }
    for(const [key,t] of tiles){
      if(tileBytes<320*1024*1024)break;
      if(keep.has(key)||!t.canvas)continue;
      tileBytes-=t.canvas.width*t.canvas.height*4;tiles.delete(key);
    }
    ctx.save();
    const finish=()=>{
    if(options.showMissing&&study.spatial){
      ctx.strokeStyle='#153e67';ctx.lineWidth=1.5/zoom;
      for(const i of missingRows){if(visible&&!visible[i])continue;const x=study.spatial[2*i],y=study.spatial[2*i+1];
        if(overlap([x,y,x,y],viewport))ctx.strokeRect(x-3/zoom,y-3/zoom,6/zoom,6/zoom)}
    }
    options.geneOverlay?.(ctx,region,centers,viewport,zoom);
    if(options.showMissing&&fallbackCenters.size)options.missingOverlay?.(ctx,region,fallbackCenters,viewport,zoom);
    };
    // While the view moves over a crowded region, rescale one picture of the whole region
    // instead of placing every cell again; the exact drawing returns when motion stops.
    const shown=Math.max(0,Math.min(viewport[2],bounds[2])-Math.max(viewport[0],bounds[0]))*Math.max(0,Math.min(viewport[3],bounds[3])-Math.max(viewport[1],bounds[1]));
    const expected=features.length*shown/Math.max(1e-9,(bounds[2]-bounds[0])*(bounds[3]-bounds[1]));
    // The same picture is already as sharp as the screen when most of the region is in view.
    const wide=4096/Math.max(bounds[2]-bounds[0],bounds[3]-bounds[1],1e-9);
    const buildWide=()=>{
      if(wideMask===visible&&wideColor===options.colorKey)return;
      wideScale=wide;
      wideBitmap=pointRaster(ctx,bounds,wideScale,4,plot=>{
        for(const f of features){const row=f.row;plot((f.bounds[0]+f.bounds[2])/2,(f.bounds[1]+f.bounds[3])/2,row<0||visible&&!visible[row]?'#9c99a1':color(row))}
      });wideMask=visible;wideColor=options.colorKey;
    };
    // Prepared while the view is still, so the first movement does not wait for it.
    if(!options.moving&&features.length>8000&&(wideMask!==visible||wideColor!==options.colorKey)&&!widePending){
      widePending=true;(globalThis.requestIdleCallback||setTimeout)(()=>{widePending=false;buildWide()},{timeout:1500});
    }
    if(expected>8000&&(options.moving||expected>16000&&wide>=zoom*.6)){
      buildWide();
      ctx.save();ctx.globalAlpha=options.opacity??.35;ctx.drawImage(wideBitmap,bounds[0],bounds[1],wideBitmap.width/wideScale,wideBitmap.height/wideScale);ctx.restore();
      options.overview?.();finish();return;
    }
    const {a,b,c,d,e,f}=ctx.getTransform();
    const camera=[a,b,c,d,e,f,ctx.canvas.width,ctx.canvas.height].join(',');
    const key=camera+','+options.borderWidth+','+options.borderColor;
    if(pickCamera!==camera){pickable=visibleFeatures(viewport);pickCamera=camera}
    const onscreen=pickable;
    // Arriving image tiles reuse the vector overlays from the last paint.
    const cellPixels=cellSize*zoom;
    const crowded=onscreen.length>16000||onscreen.length>2500&&cellPixels<5;
    // A few thousand outlines take too long for one frame. They are shown as cell-sized discs while
    // the view moves, and at rest the exact outlines are drawn off screen in short slices and swapped in.
    const big=!options.exact&&!crowded&&onscreen.length>1500;
    const want=key+'|'+options.colorKey+'|'+(options.opacity??.35);
    if(options.moving&&job){job.cancelled=true;job=null}
    const ready=big&&exactKey===want&&exactMask===visible;
    const draft=big&&(options.moving||!ready);
    if(draft&&!options.moving&&!(job&&job.key===want&&job.mask===visible)){
      if(job)job.cancelled=true;
      const task=job={key:want,mask:visible,cancelled:false},list=onscreen;
      // Two spare canvases are reused between redraws so stopping does not allocate large buffers.
      const [fill,edge]=spare.length?spare.splice(0,2):[document.createElement('canvas'),document.createElement('canvas')];
      for(const sheet of [fill,edge]){
        if(sheet.width!==ctx.canvas.width||sheet.height!==ctx.canvas.height){sheet.width=ctx.canvas.width;sheet.height=ctx.canvas.height}
        else{const pen=sheet.getContext('2d');pen.setTransform(1,0,0,1,0,0);pen.clearRect(0,0,sheet.width,sheet.height)}
      }
      const fc=fill.getContext('2d'),bc=edge.getContext('2d');
      fc.setTransform(a,b,c,d,e,f);bc.setTransform(a,b,c,d,e,f);fc.globalAlpha=options.opacity??.35;
      bc.strokeStyle=options.borderColor||'rgba(82,64,97,0.8)';bc.lineWidth=(options.borderWidth??.45)/zoom;
      let next=0;
      const slice=()=>{
        if(task.cancelled){if(!task.returned){task.returned=true;spare.push(fill,edge)}return}
        const stop=performance.now()+7;
        while(next<list.length&&performance.now()<stop){
          const end=Math.min(list.length,next+96),shades=new Map();
          for(let j=next;j<end;j++){
            const feature=list[j];if(feature.row<0||(visible&&!visible[feature.row]))continue;
            const shade=color(feature.row);
            if(feature.rings.length>1){fc.beginPath();trace(fc,feature.rings);fc.fillStyle=shade;fc.fill('evenodd');continue}
            let path=shades.get(shade);if(!path)shades.set(shade,path=new Path2D());
            trace(path,feature.rings);
          }
          for(const [shade,path] of shades){fc.fillStyle=shade;fc.fill(path)}
          if(options.borderWidth>0){bc.beginPath();for(let j=next;j<end;j++)trace(bc,list[j].rings);bc.stroke()}
          next=end;
        }
        if(next<list.length){setTimeout(slice,0);return}
        if(exactKey&&fillCanvas&&borderCanvas&&spare.length<2)spare.push(fillCanvas,borderCanvas);
        fillCanvas=fill;borderCanvas=edge;exactKey=want;exactMask=visible;fillCamera='';borderKey='';job=null;invalidate?.();
      };
      setTimeout(slice,0);
    }
    const overview=crowded||draft;
    if(overview){
      if(overviewKey!==camera||overviewMask!==visible||overviewColor!==options.colorKey){
        overviewBitmap=pointRaster(ctx,viewport,zoom,Math.max(2,Math.min(crowded?6:16,Math.round(cellPixels*.8))),(plot)=>{
          for(const f of onscreen){const row=f.row;
            const x=(f.bounds[0]+f.bounds[2])/2,y=(f.bounds[1]+f.bounds[3])/2;
            plot(x,y,row<0||visible&&!visible[row]?'#9c99a1':color(row))
          }
        });overviewKey=camera;overviewMask=visible;overviewColor=options.colorKey;
      }
      ctx.globalAlpha=options.opacity??.35;ctx.drawImage(overviewBitmap,viewport[0],viewport[1],overviewBitmap.width/zoom,overviewBitmap.height/zoom);
      ctx.restore();if(crowded)options.overview?.();
    }else if(ready){
      ctx.setTransform(1,0,0,1,0,0);ctx.globalAlpha=1;ctx.drawImage(fillCanvas,0,0);if(options.borderWidth>0&&borderCanvas)ctx.drawImage(borderCanvas,0,0);
      ctx.restore();
    }else{
    exactKey='';
    if(fillCamera!==camera||fillMask!==visible||fillColor!==options.colorKey||fillOpacity!==options.opacity){
      fillCamera=camera;fillMask=visible;fillColor=options.colorKey;fillOpacity=options.opacity;
      fillCanvas ||= document.createElement('canvas');
      const fc=fillCanvas.getContext('2d');
      if(fillCanvas.width!==ctx.canvas.width||fillCanvas.height!==ctx.canvas.height){fillCanvas.width=ctx.canvas.width;fillCanvas.height=ctx.canvas.height}
      else{fc.setTransform(1,0,0,1,0,0);fc.clearRect(0,0,fillCanvas.width,fillCanvas.height)}
      fc.setTransform(a,b,c,d,e,f);fc.globalAlpha=options.opacity??.35;
      // One fill per colour instead of one per cell; outlines with holes are filled on their own.
      const shades=new Map();
      for(const feature of onscreen){
        if(feature.row<0||(visible&&!visible[feature.row]))continue;
        const shade=color(feature.row);
        if(feature.rings.length>1){fc.beginPath();trace(fc,feature.rings);fc.fillStyle=shade;fc.fill('evenodd');continue}
        let batch=shades.get(shade);if(!batch)shades.set(shade,batch={path:new Path2D(),n:0});
        trace(batch.path,feature.rings);
        // Very large paths fill slowly, so each colour is flushed in modest batches.
        if(++batch.n>=96){fc.fillStyle=shade;fc.fill(batch.path);shades.delete(shade)}
      }
      for(const [shade,batch] of shades){fc.fillStyle=shade;fc.fill(batch.path)}
    }
    if(options.borderWidth>0&&borderKey!==key){
      borderKey=key;
      borderCanvas ||= document.createElement('canvas');
      const bc=borderCanvas.getContext('2d');
      if(borderCanvas.width!==ctx.canvas.width||borderCanvas.height!==ctx.canvas.height){borderCanvas.width=ctx.canvas.width;borderCanvas.height=ctx.canvas.height}
      else{bc.setTransform(1,0,0,1,0,0);bc.clearRect(0,0,borderCanvas.width,borderCanvas.height)}
      bc.setTransform(a,b,c,d,e,f);
      bc.strokeStyle=options.borderColor||'rgba(82,64,97,0.8)';bc.lineWidth=(options.borderWidth??.45)/zoom;
      // Border pixels depend only on the camera and always include every polygon.
      for(let i=0;i<onscreen.length;i+=512) {
        bc.beginPath();
        for(let j=i;j<Math.min(onscreen.length,i+512);j++)trace(bc,onscreen[j].rings);
        bc.stroke();
      }
    }
    ctx.setTransform(1,0,0,1,0,0);ctx.globalAlpha=1;ctx.drawImage(fillCanvas,0,0);if(options.borderWidth>0&&borderCanvas)ctx.drawImage(borderCanvas,0,0);
    ctx.restore();
    }
    finish();
  }
  function hit(x,y){
    const near=visibleFeatures([x,y,x,y]);
    for(let i=near.length-1;i>=0;i--){
      const f=near[i];
      if(f.row>=0 && overlap(f.bounds,[x,y,x,y]) && f.rings.reduce((inside,ring)=>inside!==contains(ring,x,y),false))return f.row;
    }
    return -1;
  }
  return {bounds,images,centers,missingRows,draw,hit,get imageError(){return imageError;},get imageLoading(){return pending+waitingTiles;},matched:centers.size, total:features.length};
}

// Each region has its own native coordinates. Place regions in separate overview
// panels, translating images, polygons and picking coordinates together.
export function regionOverview(entries){
  const boxes=entries.map(({layer})=>boundsOf([layer.bounds,...layer.images.map(im=>im.bounds)]));
  const width=Math.max(...boxes.map(b=>b[2]-b[0]),1);
  const height=Math.max(...boxes.map(b=>b[3]-b[1]),1);
  const gap=Math.max(width,height)*.08,columns=Math.ceil(Math.sqrt(entries.length));
  const images=[],panels=[];
  const shift=(b,x,y)=>[b[0]+x,b[1]+y,b[2]+x,b[3]+y];
  entries.forEach(({name,layer},i)=>{
    const box=boxes[i],x=(i%columns)*(width+gap)-box[0],y=Math.floor(i/columns)*(height+gap)-box[1];
    const names=new Map();
    for(const im of layer.images){
      const key=JSON.stringify([name,im.name]);
      images.push({name:key,nativeName:im.name,types:im.types,label:name+' / '+im.name,bounds:shift(im.bounds,x,y)});
      names.set(key,im.name);
    }
    panels.push({name,layer,x,y,box:shift(box,x,y),names});
  });
  return {
    bounds:boundsOf(panels.map(p=>p.box)),images,
    missingRows:entries.flatMap(p=>p.layer.missingRows),
    matched:entries.reduce((n,e)=>n+e.layer.matched,0),
    get centers(){return (function*(){for(const p of panels)for(const [i,[x,y]] of p.layer.centers)yield [i,[x+p.x,y+p.y]]})()},
    hit(x,y){for(const p of panels)if(overlap(p.box,[x,y,x,y]))return p.layer.hit(x-p.x,y-p.y);return -1},
    get imageError(){return panels.map(p=>p.layer.imageError).find(Boolean)||''},
    get imageLoading(){return panels.reduce((n,p)=>n+(p.layer.imageLoading||0),0)},
    draw(ctx,options,invalidate){
      for(const p of panels){
        if(!overlap(p.box,options.bounds))continue;
        ctx.save();ctx.translate(p.x,p.y);
        p.layer.draw(ctx,{...options,bounds:shift(options.bounds,-p.x,-p.y),image:options.image instanceof Map?new Map([...options.image].filter(([key])=>p.names.has(key)).map(([key,c])=>[p.names.get(key),c])):options.image instanceof Set?new Set([...options.image].map(key=>p.names.get(key)).filter(Boolean)):options.image===ALL_LAYERS?ALL_LAYERS:p.names.get(options.image)||''},invalidate);
        ctx.restore();
        ctx.save();ctx.fillStyle='#254a3e';ctx.font=(13/options.zoom)+'px "Source Sans",sans-serif';
        ctx.fillText(p.name,p.box[0],p.box[1]-2/options.zoom);ctx.restore();
      }
    }
  };
}

// Resolve table-defined groups within a registered region. Prefer explicit
// acquisition identifiers; use registered image footprints for unnamed images.
export function groupImages(images, centers, group, value, columns, regionMask){
  const at=(col,row)=>col.categories?col.categories[col.values[row]]:col.values[row];
  const keys=new Set(),cores=new Set(),points=[],box=emptyBounds();
  for(const [row,point] of centers){
    if(!regionMask[row]||String(at(group,row))!==value)continue;
    points.push(point);expand(box,...point);
  }
  // Include acquisition IDs even for cells without linked geometry.
  for(let row=0;row<regionMask.length;row++){
    if(!regionMask[row]||String(at(group,row))!==value)continue;
    const slide=columns.slide?at(columns.slide,row):'';
    if(columns.fov)keys.add(JSON.stringify([String(slide),String(at(columns.fov,row))]));
    if(columns.core_id)cores.add(String(at(columns.core_id,row)));
  }
  const selected=images.filter(im=>{
    const name=im.nativeName||im.name, fov=/^fov(\d+)_image-(.+)$/i.exec(name);
    if(fov&&columns.fov&&columns.slide)return keys.has(JSON.stringify([fov[2],fov[1]]));
    if(/^he_/i.test(name)&&columns.core_id)return cores.has(name.slice(3));
    return points.some(([x,y])=>x>=im.bounds[0]&&x<=im.bounds[2]&&y>=im.bounds[1]&&y<=im.bounds[3]);
  });
  return {images:selected,bounds:selected.length?boundsOf(selected.map(im=>im.bounds)):points.length?box:null};
}

export function regionsForValue(regions,group,value){
  const result=new Set();
  for(let row=0;row<group.values.length;row++){
    const key=group.categories?group.categories[group.values[row]]:group.values[row];
    if(key==null||String(key)!==value)continue;
    const region=regions.categories[regions.values[row]];
    if(region!=null)result.add(region);
  }
  return [...result];
}
