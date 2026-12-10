// Runs in a dedicated worker. File-backed slices and density bins never block a gesture.
function pointWorker(){
  let file,retained=0;
  const cache=new Map(),indexes=new Map(),jobs=new Map();
  async function read(b,gene){
    if(gene>=b.width)return new DataView(new ArrayBuffer(0));
    if(!indexes.has(b.start))indexes.set(b.start,file.slice(b.offsets,b.start).arrayBuffer().then(buf=>new Uint32Array(buf)));
    const offsets=await indexes.get(b.start),lo=offsets[gene],hi=offsets[gene+1];
    if(lo>hi||hi>b.records)throw Error('Invalid molecule index.');
    const key=b.start+':'+gene;
    if(cache.has(key))return cache.get(key);
    const part=new DataView(await file.slice(b.start+16*lo,b.start+16*hi).arrayBuffer());
    if(!cache.has(key)){
      cache.set(key,part);retained+=part.byteLength;
      while(retained>160*1024*1024&&cache.size){const k=cache.keys().next().value;retained-=cache.get(k).byteLength;cache.delete(k)}
    }
    return part;
  }
  self.onmessage=async({data:q})=>{
    if(q.file){file=q.file;return}
    const {id,region,gene,blocks,bounds,scale,mask}=q;
    jobs.set(region,id);
    try{
      const parts=[];
      for(let i=0;i<blocks.length;i+=12){
        if(jobs.get(region)!==id){self.postMessage({id,stale:true});return}
        parts.push(...await Promise.all(blocks.slice(i,i+12).map(b=>read(b,gene))));
      }
      const count=parts.reduce((n,p)=>n+p.byteLength/16,0);
      const dense=count>25000&&scale<.15;
      const step=5/scale,w=Math.ceil((bounds[2]-bounds[0])/step)+1,h=Math.ceil((bounds[3]-bounds[1])/step)+1;
      const bins=dense?new Uint32Array(w*h):null;
      const chunks=[];let chunk,used=0,total=0;
      for(const part of parts){
        for(let i=0;i<part.byteLength;i+=16){
          const x=part.getFloat32(i,true),y=part.getFloat32(i+4,true);
          if(x<bounds[0]||y<bounds[1]||x>bounds[2]||y>bounds[3]||mask&&!mask[part.getInt32(i+8,true)])continue;
          total++;
          if(bins){bins[Math.floor((y-bounds[1])/step)*w+Math.floor((x-bounds[0])/step)]++;continue}
          if(!chunk||used===chunk.byteLength){chunk=new Uint8Array(16384*16);chunks.push(chunk);used=0}
          chunk.set(new Uint8Array(part.buffer,i,16),used);used+=16;
        }
      }
      const buffer=bins?.buffer||new ArrayBuffer(total*16);
      if(!bins){const target=new Uint8Array(buffer);let at=0;for(const c of chunks){const bytes=c.subarray(0,Math.min(c.length,target.length-at));target.set(bytes,at);at+=bytes.length}}
      self.postMessage({id,buffer,dense,step,w,total},[buffer]);
    }catch(error){self.postMessage({id,error:error.message})}
  };
}
export function pointQueries(file){
  const url=URL.createObjectURL(new Blob(['('+pointWorker.toString()+')()'],{type:'text/javascript'}));
  const worker=new Worker(url);URL.revokeObjectURL(url);
  let id=0;const callbacks=new Map();
  worker.onmessage=({data})=>{const job=callbacks.get(data.id);if(job){callbacks.delete(data.id);data.error?job.reject(Error(data.error)):job.resolve(data)}};
  function fail(error){for(const job of callbacks.values())job.reject(error);callbacks.clear()}
  worker.onerror=e=>fail(Error(e.message||'Molecule worker failed.'));
  worker.postMessage({file});
  return {query(q){return new Promise((resolve,reject)=>{const key=++id;callbacks.set(key,{resolve,reject});worker.postMessage({...q,id:key})})},
    close(){worker.terminate();fail(Error('Study closed.'))}};
}
