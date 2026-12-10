// Transcript coordinates read directly from a SpatialData points element (Parquet).
// Row groups carry x/y ranges, so only the blocks that overlap the view are read, and only their
// x, y and target columns. Decoded blocks stay in memory, so changing gene in the same area is immediate.
import {parquetParts} from './shape-reader.js';
const {Cursor,snappy,unpack}=parquetParts;
const utf8=new TextDecoder();

// Self-contained so it can run in a worker (built from source below) or, failing that, in the page.
function pointKit(read){
  const cache=new Map();let retained=0;
  function column(bytes,col){
    const src=new Cursor(bytes),text=col.type===6,wide=col.type===5;
    if(!text&&col.type!==4&&!wide)throw Error('Unsupported transcript column type.');
    if(![0,1].includes(col.codec))throw Error('Transcript files must use Snappy or no compression.');
    const out=text?new Int32Array(col.count).fill(-1):new Float32Array(col.count).fill(NaN);
    let names=[],lookup=null,dict=null,at=0;
    const number=data=>{const v=wide?data.view.getFloat64(data.at,true):data.view.getFloat32(data.at,true);data.at+=wide?8:4;return v};
    while(at<col.count){
      const page=src.value(12),raw=src.slice(page[3]),data=new Cursor(col.codec===1?snappy(raw,page[2]):raw);
      if(page[1]===2){
        const n=page[7][1];
        if(text){names=[];for(let i=0;i<n;i++)names.push(utf8.decode(data.slice(data.int32())))}
        else{dict=new Float32Array(n);for(let i=0;i<n;i++)dict[i]=number(data)}
        continue;
      }
      if(page[1]!==0)throw Error('Unsupported transcript page layout.');
      const count=page[5][1],encoding=page[5][2];
      const defined=col.optional?unpack(new Cursor(data.slice(data.int32())),1,count):null;
      let n=count;if(defined){n=0;for(let i=0;i<count;i++)n+=defined[i]}
      if(encoding===2||encoding===8){
        const ids=n?unpack(data,data.byte(),n):[];let k=0;
        for(let row=0;row<count;row++){if(defined&&!defined[row])continue;out[at+row]=text?ids[k++]:dict[ids[k++]]}
      }else if(encoding===0){
        for(let row=0;row<count;row++){
          if(defined&&!defined[row])continue;
          if(!text){out[at+row]=number(data);continue}
          const name=utf8.decode(data.slice(data.int32()));
          lookup??=new Map(names.map((v,i)=>[v,i]));
          if(!lookup.has(name)){lookup.set(name,names.length);names.push(name)}
          out[at+row]=lookup.get(name);
        }
      }else throw Error('Unsupported transcript page encoding.');
      at+=count;
    }
    return text?{codes:out,names}:out;
  }
  // A decoded block is regrouped by target once, so any target is then a direct slice.
  function block(b){
    if(cache.has(b.key)){const hit=cache.get(b.key);cache.delete(b.key);cache.set(b.key,hit);return hit}
    const job=(async()=>{
      const [x,y,target,where]=await Promise.all([b.x,b.y,b.target,b.comp].map(async col=>col?column(new Uint8Array(await read(b.file,col.start,col.length)),col):null));
      const {codes,names}=target,starts=new Uint32Array(names.length+1);
      for(let k=0;k<codes.length;k++)if(codes[k]>=0)starts[codes[k]+1]++;
      for(let c=0;c<names.length;c++)starts[c+1]+=starts[c];
      const xy=new Float32Array(2*starts[names.length]),filled=new Uint32Array(names.length),comp=where?new Uint8Array(starts[names.length]):null;
      for(let k=0;k<codes.length;k++){const c=codes[k];if(c<0)continue;const slot=starts[c]+filled[c]++;xy[2*slot]=x[k];xy[2*slot+1]=y[k];if(comp)comp[slot]=where.codes[k]<0?255:where.codes[k]}
      return {names,starts,xy,comp,places:where?where.names:null};
    })();
    const bytes=b.rows*8;cache.set(b.key,job);sizes.set(b.key,bytes);retained+=bytes;
    job.catch(()=>{if(cache.get(b.key)===job){cache.delete(b.key);retained-=bytes}});
    for(const [key] of cache){if(retained<=320*1024*1024||cache.size<=1)break;if(key===b.key)continue;cache.delete(key);retained-=sizes.get(key)||0}
    return job;
  }
  const sizes=new Map();
  async function points({id,block:b,genes}){
    const part=await block(b);
    const at=genes.map(gene=>part.names.indexOf(gene));
    const lists=at.map(c=>c<0?new Float32Array(0):part.xy.slice(2*part.starts[c],2*part.starts[c+1]));
    // Subcellular compartment of each molecule, as codes into `places`.
    const comps=part.comp?at.map(c=>c<0?new Uint8Array(0):part.comp.slice(part.starts[c],part.starts[c+1])):null;
    return {id,lists,comps,places:part.places};
  }
  return {points};
}
// The worker decodes; the page reads the bytes it asks for, since the page holds the study's files.
function startWorker(){
  const body='const utf8=new TextDecoder();\n'+Cursor+'\n'+snappy+'\n'+unpack+'\n'+pointKit+
    '\nconst reads=new Map();let seq=0;const kit=pointKit((file,start,length)=>new Promise((resolve,reject)=>{const rid=++seq;reads.set(rid,{resolve,reject});self.postMessage({read:{rid,file,start,length}})}));'+
    'self.onmessage=async({data})=>{if(data.reply){const w=reads.get(data.reply);reads.delete(data.reply);data.error?w.reject(Error(data.error)):w.resolve(data.buffer);return}'+
    'try{const r=await kit.points(data);self.postMessage(r,[...r.lists,...(r.comps||[])].map(l=>l.buffer))}catch(e){self.postMessage({id:data.id,error:e.message||String(e)})}};';
  const url=URL.createObjectURL(new Blob([body],{type:'text/javascript'})),worker=new Worker(url);
  URL.revokeObjectURL(url);return worker;
}

export async function nativePointSource(store){
  let elements;
  try{elements=await store.list('points')}catch{return null}
  if(!elements?.length)return null;
  const regions=new Map();
  const handles=new Map();
  const open=async path=>{if(!handles.has(path))handles.set(path,(store.rangeFile||store.file)(path));return handles.get(path)};
  const readBytes=async(path,start,length)=>(await open(path)).slice(start,start+length).arrayBuffer();
  const number=(bytes,type)=>{
    if(!bytes||bytes.length<(type===5?8:4))return null;
    const view=new DataView(bytes.buffer,bytes.byteOffset,bytes.byteLength);
    return type===5?view.getFloat64(0,true):view.getFloat32(0,true);
  };
  async function part(path){
    const file=await open(path);
    if(!file)return null;
    const tail=new Uint8Array(await file.slice(file.size-8,file.size).arrayBuffer());
    if(utf8.decode(tail.subarray(4))!=='PAR1')throw Error('Invalid transcript file: '+path);
    const length=new DataView(tail.buffer).getUint32(0,true);
    const footer=new Cursor(new Uint8Array(await file.slice(file.size-8-length,file.size-8).arrayBuffer())).value(12);
    const optional=new Map(footer[2].map(s=>[utf8.decode(s[4]),s[3]===1]));
    return footer[4].map((group,i)=>{
      const columns=Object.fromEntries(group[1].map(c=>[utf8.decode(c[3][3][0]),c[3]]));
      const spec=(name,needed=true)=>{const m=columns[name];if(!m){if(needed)throw Error('Transcript files need x, y and target columns.');return null}
        return {start:m[11]||m[9],length:m[7],type:m[1],codec:m[4],count:m[5],optional:optional.get(name),dataStart:m[9]}};
      const range=name=>{const m=columns[name],s=m[12]||{};return [number(s[6]??s[2],m[1]),number(s[5]??s[1],m[1])]};
      const [x0,x1]=range('x'),[y0,y1]=range('y'),known=[x0,x1,y0,y1].every(Number.isFinite);
      return {key:path+'#'+i,file:path,rows:group[3],x:spec('x'),y:spec('y'),target:spec('target'),comp:spec('CellComp',false),
        bounds:known?[x0,y0,x1,y1]:[-Infinity,-Infinity,Infinity,Infinity]};
    });
  }
  function element(region){
    const tail=String(region).replace(/^cell_boundaries[-_]/,'');
    return elements.find(n=>n===region)||elements.find(n=>n.endsWith('-'+tail)||n.endsWith('_'+tail))||(elements.length===1?elements[0]:null);
  }
  function prepare(region){
    const name=element(region);
    if(!name)return Promise.resolve([]);
    if(!regions.has(name)){
      const state={blocks:null};
      state.promise=(async()=>{
        const base='points/'+name+'/points.parquet',blocks=[];
        for(let i=0;;i+=8){
          const batch=await Promise.all(Array.from({length:8},(_,k)=>part(base+'/part.'+(i+k)+'.parquet')));
          for(const found of batch)if(found)blocks.push(...found);
          if(batch.some(found=>!found))break;
        }
        if(!blocks.length){const single=await part(base);if(single)blocks.push(...single)}
        state.blocks=blocks;return blocks;
      })();
      state.promise.catch(()=>regions.delete(name));
      regions.set(name,state);
    }
    return regions.get(name).promise;
  }
  // Target names come from the first block's dictionary; a 1M-molecule block carries the whole panel.
  const first=(await prepare(elements[0]))[0];
  if(!first)return null;
  const head=await open(first.key.split('#')[0]),col=first.target;
  let targets=[];
  if(col.dataStart>col.start){
    const src=new Cursor(new Uint8Array(await head.slice(col.start,col.dataStart).arrayBuffer())),page=src.value(12);
    if(page[1]===2){
      const raw=src.slice(page[3]),data=new Cursor(col.codec===1?snappy(raw,page[2]):raw);
      for(let i=0;i<page[7][1];i++)targets.push(utf8.decode(data.slice(data.int32())));
    }
  }
  if(!targets.length)return null;
  targets.sort((a,b)=>a.localeCompare(b));
  // Molecules for (block, target) pairs are kept in the page, so panning, zooming and redrawing need no reader.
  const lanes=Math.max(1,Math.min(3,(globalThis.navigator?.hardwareConcurrency||4)-2)),workers=[],waiting=new Map();
  const have=new Map(),flying=new Set(),failed=new Map(),where=new WeakMap();
  let seq=0,local,broken=typeof Worker!=='function',queue=[],held=0,version=0,changed=()=>{},error='';
  const id=(block,gene)=>block.key+'|'+gene;
  function lane(block){
    let h=0;for(let i=0;i<block.key.length;i++)h=(h*31+block.key.charCodeAt(i))>>>0;
    const k=h%lanes;
    if(!workers[k]){
      const worker=workers[k]=startWorker();
      worker.onmessage=({data})=>{
        if(data.read){
          const {rid,file,start,length}=data.read;
          readBytes(file,start,length).then(buffer=>worker.postMessage({reply:rid,buffer},[buffer]),e=>worker.postMessage({reply:rid,error:e.message||String(e)}));
          return;
        }
        const entry=waiting.get(data.id);if(!entry)return;waiting.delete(data.id);data.error?entry.reject(Error(data.error)):entry.resolve(data);
      };
      worker.onerror=e=>{for(const entry of waiting.values())entry.reject(Error(e.message||'Transcript reader failed.'));waiting.clear()};
    }
    return workers[k];
  }
  function ask(block,genes){
    const job={id:++seq,block,genes};
    if(broken){local??=pointKit(readBytes);return local.points(job)}
    let worker;try{worker=lane(block)}catch{broken=true;return ask(block,genes)}
    return new Promise((resolve,reject)=>{waiting.set(job.id,{resolve,reject});worker.postMessage(job)});
  }
  function pump(){
    while(flying.size<lanes*2&&queue.length){
      const {block}=queue[0],genes=[];
      queue=queue.filter(item=>{if(item.block!==block)return true;genes.push(item.gene);return false});
      const keys=genes.map(gene=>id(block,gene));
      for(const key of keys)flying.add(key);
      ask(block,genes).then(({lists,comps,places})=>{
        lists.forEach((xy,i)=>{have.set(keys[i],xy);held+=xy.byteLength;if(comps)where.set(xy,{codes:comps[i],names:places})});
        for(const [key,xy] of have){if(held<=256*1024*1024)break;if(keys.includes(key))continue;have.delete(key);held-=xy.byteLength}
      },e=>{error=e.message;for(const key of keys)failed.set(key,e.message)}).finally(()=>{for(const key of keys)flying.delete(key);version++;changed();pump()});
    }
  }
  return {native:true,targets,compartments:[],prepare,
    // Molecules of one target in one block, or undefined while they are still being read.
    peek(block,gene){const key=id(block,gene),xy=have.get(key);if(xy){have.delete(key);have.set(key,xy)}return xy||(failed.has(key)?new Float32Array(0):undefined)},
    // Replace the reading queue with what the current view lacks, nearest first.
    want(items){queue=items.filter(({block,gene})=>{const key=id(block,gene);return !have.has(key)&&!flying.has(key)&&!failed.has(key)});pump()},
    // Compartment codes and their names for a list returned by peek, when the study records them.
    placeOf:xy=>where.get(xy)||null,hasPlaces:!!first.comp,
    get loading(){return flying.size+queue.length},get version(){return version},get error(){return error},
    set onchange(fn){changed=fn||(()=>{})},
    ready:region=>!element(region)||!!regions.get(element(region))?.blocks,
    available:region=>!!element(region),
    blocks(region,bounds){
      const all=regions.get(element(region))?.blocks||[];
      return all.filter(b=>b.bounds[0]<=bounds[2]&&b.bounds[2]>=bounds[0]&&b.bounds[1]<=bounds[3]&&b.bounds[3]>=bounds[1]);
    },
    close(){for(const worker of workers)worker?.terminate();for(const entry of waiting.values())entry.reject(Error('Study closed.'));waiting.clear();queue=[];changed=()=>{}}};
}
