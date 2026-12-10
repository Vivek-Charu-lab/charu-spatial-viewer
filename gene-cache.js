// One-time gene index prepared in the browser for studies that ship without one.
// The stored matrix is cell-major, so a single gene needs a pass over everything. The first gene
// request makes that pass once, in background workers, and regroups every value by gene into parts
// kept in this browser's storage. Later genes, and later visits, read only their own slices.
import {studyFingerprint} from './companion.js';
import {runJob,pool} from './workers.js';

const hex=bytes=>Array.from(bytes,b=>b.toString(16).padStart(2,'0')).join('');
let opened;
function parts(mode){
  opened??=new Promise((resolve,reject)=>{
    const open=indexedDB.open('charu-gene-index',1);
    open.onupgradeneeded=()=>open.result.createObjectStore('parts');
    open.onsuccess=()=>resolve(open.result);open.onerror=open.onblocked=()=>reject(Error('Browser storage unavailable.'));
  });
  return opened.then(db=>db.transaction('parts',mode));
}
const load=async key=>{const tx=await parts('readonly');return new Promise((resolve,reject)=>{const q=tx.objectStore('parts').get(key);q.onsuccess=()=>resolve(q.result);q.onerror=()=>reject(q.error)})};
const save=async(key,value)=>{const tx=await parts('readwrite');return new Promise((resolve,reject)=>{tx.objectStore('parts').put(value,key);tx.oncomplete=()=>resolve();tx.onerror=tx.onabort=()=>reject(tx.error||Error('Browser storage is full.'))})};

const codecsOk=list=>list.every(c=>['bytes','zstd','gzip','zlib'].includes(c.name)&&c.configuration?.endian!=='big');
async function arraySpec(store,path,handles){
  const meta=await store.meta(path),sharding=meta.codecs.length===1&&meta.codecs[0].name==='sharding_indexed'?meta.codecs[0].configuration:null;
  if(!sharding||meta.shape.length!==1||!codecsOk(sharding.codecs)||sharding.index_codecs.some(c=>!['bytes','crc32c'].includes(c.name)))return null;
  const shardSize=meta.chunk_grid.configuration.chunk_shape[0],inner=sharding.chunk_shape[0];
  if(shardSize%inner)return null;
  const sep=meta.chunk_key_encoding.configuration?.separator||'/',files=[];
  for(let s=0;s<Math.ceil(meta.shape[0]/shardSize);s++){
    const rel=path+'/'+(meta.chunk_key_encoding.name==='default'?'c'+sep+s:String(s));
    const file=await (store.rangeFile||store.file)(rel);
    if(file){handles.set(rel,file);files.push({id:rel,size:file.size})}else files.push(null);
  }
  return {files,shardSize,inner,total:meta.shape[0],dtype:meta.data_type,codecs:sharding.codecs,crc:sharding.index_codecs.some(c=>c.name==='crc32c'),atEnd:sharding.index_location!=='start'};
}

export async function browserSource(study,source){
  const {store,n}=study,path=source.nativePath,genes=source.names.length;
  if(!path||pool.broken||typeof indexedDB==='undefined')return source;
  const handles=new Map(),reader=(id,start,length)=>handles.get(id).slice(start,start+length).arrayBuffer();
  const [indices,data]=await Promise.all([arraySpec(store,path+'/indices',handles),arraySpec(store,path+'/data',handles)]);
  if(!indices||!data||indices.total!==data.total)return source;
  if(!['int32','uint32','int16','uint16'].includes(indices.dtype)||!['float64','float32','int32','uint32','int16','uint16','uint8','int8'].includes(data.dtype))return source;
  const {idHash,rootHash}=await studyFingerprint(study);
  const geneHash=hex(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(source.names.join('\0')))));
  const id=[idHash,rootHash,geneHash,source.matrix,n,genes,indices.total].join('|');
  const state={ready:false,failed:false,job:null,listeners:new Set(),blobs:null,offsets:null};
  const cache=new Map();

  function adopt(counts,blobs){
    // Per part, where each gene's slice starts (in entries).
    const segments=blobs.length;state.offsets=[];
    for(let k=0;k<segments;k++){
      const starts=new Float64Array(genes+1);
      for(let g=0;g<genes;g++)starts[g+1]=starts[g]+counts[k*genes+g];
      state.offsets.push(starts);
    }
    state.blobs=blobs;state.ready=true;
  }
  async function restore(){
    const meta=await load(id+'|meta');
    if(!meta?.complete||meta.genes!==genes||meta.n!==n)return false;
    const blobs=await Promise.all(Array.from({length:meta.segments},(_,k)=>load(id+'|'+k)));
    const counts=new Uint32Array(meta.counts);
    for(let k=0;k<blobs.length;k++){
      let total=0;for(let g=0;g<genes;g++)total+=counts[k*genes+g];
      if(!(blobs[k] instanceof Blob)||blobs[k].size!==total*8)return false;
    }
    adopt(counts,blobs);return true;
  }
  async function build(){
    const pointers=Float64Array.from((await store.array(path+'/indptr')).data,Number),total=pointers[n];
    if(total!==indices.total)throw Error('Matrix pointers differ from the stored values.');
    const span=4_500_000,segments=Math.ceil(total/span);
    const counts=new Uint32Array(segments*genes);
    let next=0,done=0;
    const tell=()=>{for(const fn of state.listeners)fn(Math.min(99,Math.round(100*done/segments)))};
    async function lane(){
      while(next<segments){
        const k=next++,a=k*span,b=Math.min(total,a+span);
        const result=await runJob({kind:'csr',indices,data,a,b,pointers,genes},[],reader);
        counts.set(result.counts,k*genes);
        await save(id+'|'+k,new Blob([result.buffer]));
        done++;tell();
      }
    }
    await Promise.all(Array.from({length:Math.min(pool.limit,segments)},lane));
    await save(id+'|meta',{segments,genes,n,total,counts:counts.buffer,complete:true,at:Date.now()});
    if(!await restore())throw Error('The prepared gene index could not be read back.');
  }
  // A finished index from an earlier visit is picked up without any gene request.
  const found=restore().catch(()=>false);

  let start=()=>{};
  async function read(gene,progress=()=>{},active=()=>true){
    if(cache.has(gene))return cache.get(gene);
    if(!Number.isInteger(gene)||gene<0||gene>=genes)throw Error('Unknown gene.');
    await found;
    if(!state.ready&&!state.failed){
      start();
      state.listeners.add(progress);
      try{await state.job}finally{state.listeners.delete(progress)}
    }
    if(!active())throw Error('Gene selection changed.');
    if(!state.ready)return source.read(gene,progress,active);
    const values=new Float64Array(n);
    await Promise.all(state.blobs.map(async(blob,k)=>{
      const starts=state.offsets[k],count=starts[gene+1]-starts[gene];
      if(!count)return;
      const bytes=await blob.slice(starts[gene]*8,starts[gene+1]*8).arrayBuffer();
      const rows=new Uint32Array(bytes,0,count),amounts=new Float32Array(bytes,count*4,count);
      for(let i=0;i<count;i++)values[rows[i]]+=amounts[i];
    }));
    if(cache.size===6)cache.delete(cache.keys().next().value);
    cache.set(gene,values);return values;
  }
  start=()=>{state.job??=build().catch(error=>{state.failed=true;state.error=error.message})};
  // A folder on this computer costs no download, so its index is prepared as soon as the study is open.
  if(!await found&&!store.remote)setTimeout(start,3000);
  return {...source,browser:true,read,get indexed(){return state.ready},get preparing(){return !state.ready&&!state.failed},get prepareError(){return state.error||''}};
}
