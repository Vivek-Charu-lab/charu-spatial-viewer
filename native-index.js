import {studyFingerprint} from './companion.js';
import {browserSource} from './gene-cache.js';

const hex=bytes=>Array.from(bytes,b=>b.toString(16).padStart(2,'0')).join('');
const hash=async bytes=>hex(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)));
const providers=new WeakMap();

// A sandboxed local document can send a payload on file:// without file-origin fetch access.
// Pin the response to this iframe and request. Never run index content in the viewer.
function localPayload(url,timeout=15000){
  return new Promise((resolve,reject)=>{
    const frame=document.createElement('iframe'),token=crypto.randomUUID();
    const finish=(fn,value)=>{clearTimeout(timer);window.removeEventListener('message',receive);frame.remove();fn(value)};
    function receive(event){
      if(event.source===frame.contentWindow&&event.data?.token===token)finish(resolve,event.data.payload);
    }
    const timer=setTimeout(()=>finish(reject,Error('Local count index unavailable.')),timeout);
    window.addEventListener('message',receive);
    frame.hidden=true;frame.setAttribute('sandbox','allow-scripts');
    frame.onerror=()=>finish(reject,Error('Local count index unavailable.'));
    frame.src=url+'#'+token;document.body.append(frame);
  });
}

async function verifiedSource(study,source){
  const {idHash,rootHash}=await studyFingerprint(study);
  const geneHash=await hash(new TextEncoder().encode(source.names.join('\0')));
  const folder=source.matrix==='X'?'expression-X':'counts';
  const dir=new URL('.charu-private/'+folder+'/'+idHash+'-'+geneHash+'/',document.baseURI);
  let manifest;
  try{manifest=await localPayload(new URL('manifest.html',dir),2500)}catch{return source}
  if(manifest.format!=='charu-local-genes-v1'||manifest.n!==study.n||manifest.width!==source.names.length||
     (manifest.matrix??'layers/counts')!==(source.matrix??'layers/counts')||manifest.block!==8*1024*1024||manifest.idHash!==idHash||manifest.geneHash!==geneHash||
     manifest.rootHash!==rootHash||manifest.hashes.length!==source.names.length)throw Error('Local count index identity differs from this study.');
  // Verify every physical source shard once per open. File size, folder name, and cell IDs
  // alone cannot distinguish two studies with revised values in the same matrix.
  const checks=[];
  await Promise.all(Object.entries(manifest.files).map(async([path,ref])=>{
    if(!/^(zarr\.json|(indices|indptr|data)\/(zarr\.json|c\/\d+))$/.test(path))throw Error('Invalid native count index path.');
    const file=await study.store.file(source.nativePath+'/'+path);
    if(file?.size!==ref.size||ref.hashes.length!==Math.ceil(file.size/manifest.block))throw Error('Native counts differ from the local index.');
    ref.hashes.forEach((expected,i)=>checks.push(async()=>{
      const start=i*manifest.block;
      if(await hash(await file.slice(start,start+manifest.block).arrayBuffer())!==expected)throw Error('Native count checksum differs from the local index.');
    }));
  }));
  // Limit outstanding reads to 48 MiB, including when a folder has many shards.
  let next=0;
  async function verifyBlocks(){while(next<checks.length)await checks[next++]()}
  await Promise.all(Array.from({length:Math.min(6,checks.length)},verifyBlocks));
  const cache=new Map();
  async function read(gene){
    if(!Number.isInteger(gene)||gene<0||gene>=source.names.length)throw Error('Unknown gene.');
    if(cache.has(gene))return cache.get(gene);
    const encoded=await localPayload(new URL(gene+'.html',dir));
    const compressed=Uint8Array.fromBase64?Uint8Array.fromBase64(encoded):Uint8Array.from(atob(encoded),c=>c.charCodeAt(0));
    if(await hash(compressed)!==manifest.hashes[gene])throw Error('Local gene column failed its checksum.');
    const bytes=await new Response(new Blob([compressed]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
    const vector=decodeColumn(bytes,study.n);
    if(cache.size>=4)cache.delete(cache.keys().next().value);
    cache.set(gene,vector);
    return vector;
  }
  return {...source,indexed:true,read};
}

function decodeColumn(bytes,n){
  const count=bytes.byteLength/12;
  if(!Number.isInteger(count)||count>n)throw Error('Invalid gene column length.');
  const deltas=new Uint32Array(bytes,0,count),raw=new DataView(bytes,count*4);
  const vector=new Float64Array(n);
  let row=0;
  for(let i=0;i<count;i++){
    row+=deltas[i];
    if(row>=n||(i&&deltas[i]===0))throw Error('Invalid gene row.');
    vector[row]=raw.getFloat64(i*8,true);
  }
  return vector;
}

// A hosted study can carry its own gene index in charu-index/<matrix>/ (see tools/pack_hosted_index.py).
// Each gene is one byte range of genes.bin, so a public viewer never scans the whole matrix.
async function hostedSource(study,source){
  const folder='charu-index/'+(source.matrix==='X'?'expression-X':'counts')+'/';
  const listing=await study.store.file(folder+'manifest.json');
  if(!listing)return null;
  const manifest=JSON.parse(await listing.text());
  const {idHash,rootHash}=await studyFingerprint(study);
  const geneHash=await hash(new TextEncoder().encode(source.names.join('\0')));
  const width=source.names.length;
  if(manifest.format!=='charu-hosted-genes-v1'||manifest.n!==study.n||manifest.width!==width||manifest.matrix!==source.matrix||
     manifest.idHash!==idHash||manifest.geneHash!==geneHash||manifest.rootHash!==rootHash||
     manifest.offsets?.length!==width+1||manifest.hashes?.length!==width)throw Error('The hosted gene index belongs to a different study revision.');
  const packed=await (study.store.rangeFile||study.store.file)(folder+'genes.bin');
  if(packed?.size!==manifest.size)throw Error('The hosted gene index is incomplete.');
  const cache=new Map();
  async function read(gene){
    if(!Number.isInteger(gene)||gene<0||gene>=width)throw Error('Unknown gene.');
    if(cache.has(gene))return cache.get(gene);
    const compressed=new Uint8Array(await packed.slice(manifest.offsets[gene],manifest.offsets[gene+1]).arrayBuffer());
    if(await hash(compressed)!==manifest.hashes[gene])throw Error('Hosted gene column failed its checksum.');
    const bytes=await new Response(new Blob([compressed]).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer();
    const vector=decodeColumn(bytes,study.n);
    if(cache.size>=6)cache.delete(cache.keys().next().value);
    cache.set(gene,vector);
    return vector;
  }
  return {...source,indexed:true,hosted:true,read};
}

export async function localCountSource(study,source){
  if(!source?.matrix)return source;
  if(!providers.has(study))providers.set(study,new Map());
  const matrices=providers.get(study);
  if(!matrices.has(source.matrix))matrices.set(source.matrix,(async()=>{
    const hosted=await hostedSource(study,source);
    if(hosted)return hosted;
    const local=location.protocol==='file:'||['localhost','127.0.0.1','[::1]'].includes(location.hostname);
    // Without a shipped index, the browser prepares its own on the first gene request.
    const fallback=()=>browserSource(study,source).catch(()=>source);
    if(study.store.remote||!source.nativePath||!local)return fallback();
    const prepared=await verifiedSource(study,source).catch(()=>null);
    return prepared?.indexed?prepared:fallback();
  })().catch(e=>({...source,indexError:e.message})));
  return matrices.get(source.matrix);
}
