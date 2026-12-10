// A small pool of background workers shared by image decoding and gene-index preparation.
const workerUrl=new URL('./image-worker.js',import.meta.url),execUrl=new URL('./vendor/zstd/wasm_exec.js',import.meta.url),wasmUrl=new URL('./vendor/zstd/decode.wasm',import.meta.url);
export const pool={limit:Math.max(1,Math.min(4,(globalThis.navigator?.hardwareConcurrency||4)-2)),workers:0,idle:[],waiting:[],jobs:new Map(),seq:0,broken:typeof Worker!=='function'};
// `reader(file,start,length)` answers a worker's request for bytes. Files picked from disk are read by the
// page, because a worker started from a local page is not always allowed to read them.
export function runJob(job,transfer=[],reader=null){
  return new Promise((resolve,reject)=>{
    if(pool.broken){reject(Error('Background workers unavailable.'));return}
    const start=w=>{const id=++pool.seq;pool.jobs.set(id,{resolve,reject,reader});w.postMessage({id,job:{...job,exec:String(execUrl),wasm:String(wasmUrl)}},transfer)};
    const free=pool.idle.pop();
    if(free)return start(free);
    if(pool.workers>=pool.limit){pool.waiting.push(start);return}
    let w;try{w=new Worker(workerUrl)}catch(e){pool.broken=true;reject(e);return}
    pool.workers++;
    w.onmessage=({data})=>{
      if(data.read){
        const {rid,file,start,length}=data.read,job=pool.jobs.get(data.id);
        Promise.resolve().then(()=>job.reader(file,start,length)).then(buffer=>w.postMessage({reply:rid,buffer},[buffer]),error=>w.postMessage({reply:rid,error:error.message||String(error)}));
        return;
      }
      const entry=pool.jobs.get(data.id);pool.jobs.delete(data.id);
      const next=pool.waiting.shift();next?next(w):pool.idle.push(w);
      data.error?entry?.reject(Error(data.error)):entry?.resolve(data);
    };
    w.onerror=()=>{pool.broken=true;for(const entry of pool.jobs.values())entry.reject(Error('Background workers unavailable.'));pool.jobs.clear()};
    start(w);
  });
}
