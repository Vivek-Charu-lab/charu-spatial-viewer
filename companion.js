import {pointQueries} from './point-query.js';
// The last 16 bytes locate the manifest. Every indexed read uses local Blob.slice().
const encoder = new TextEncoder();
async function sha256(bytes) {
  return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)), b=>b.toString(16).padStart(2,'0')).join('');
}
const fingerprints = new WeakMap();
export function studyFingerprint(study) {
  if (!fingerprints.has(study)) {
    const pending=Promise.all([
      study.getIds().then(ids=>sha256(encoder.encode(ids.join('\0')))),
      study.store.bytes('zarr.json').then(sha256)
    ]).then(([idHash,rootHash])=>({idHash,rootHash})).catch(error=>{
      fingerprints.delete(study);
      throw error;
    });
    fingerprints.set(study,pending);
  }
  return fingerprints.get(study);
}
export async function openCompanion(file, study) {
  const footer = await file.slice(-16).arrayBuffer();
  if (footer.byteLength!==16 || new TextDecoder().decode(footer.slice(8))!=='CHARUIDX') throw Error('Choose a CHARU companion file.');
  const size=Number(new DataView(footer).getBigUint64(0,true)), end=file.size-16-size;
  if(size<1 || size>64*1024*1024 || end<0) throw Error('Invalid companion manifest length.');
  const m=JSON.parse(await file.slice(end,end+size).text());
  const fingerprint=await studyFingerprint(study);
  if(m.format!=='charu-companion-1'||m.n!==study.n||m.table!==study.tableName||m.idHash!==fingerprint.idHash||m.rootHash!==fingerprint.rootHash)
    throw Error('Companion and study fingerprints differ. Choose the matching export.');
  const counts=m.counts,points=m.points, cache=new Map();
  let retained=0;
  for(const b of [...counts,...points]) {
    const width=b.width??m.genes.length, stride=b.region?16:8;
    if(![b.start,b.offsets,b.records,width].every(Number.isSafeInteger)||b.offsets<0||b.records<0||width<1||b.start!==b.offsets+4*(width+1)||b.start+b.records*stride>end)throw Error('Invalid companion block.');
  }
  if(!m.missing.every(i=>Number.isInteger(i)&&i>=0&&i<m.n))throw Error('Invalid missing-cell index.');
  async function records(block,gene,stride) {
    if(gene>=(block.width??m.genes.length))return new ArrayBuffer(0);
    const key=block.start+':'+gene;
    if(cache.has(key))return cache.get(key);
    block.index??=file.slice(block.offsets,block.start).arrayBuffer().then(buf=>new Uint32Array(buf));
    const offsets=await block.index;
    const lo=offsets[gene],hi=offsets[gene+1];
    if(hi<lo||hi>block.records)throw Error('Invalid gene offsets.');
    const data=await file.slice(block.start+lo*stride,block.start+hi*stride).arrayBuffer();
    if(!cache.has(key)){
      cache.set(key,data);retained+=data.byteLength;
      while(retained>64*1024*1024&&cache.size){const first=cache.keys().next().value;retained-=cache.get(first).byteLength;cache.delete(first)}
    }
    return data;
  }
  const vectors=new Map();
  async function read(gene) {
    if(vectors.has(gene))return vectors.get(gene);
    const values=new Float64Array(study.n);
    for(const part of await Promise.all(counts.map(b=>records(b,gene,8)))){
      const pairs=new Uint32Array(part);
      for(let j=0;j<pairs.length;j+=2){
        if(pairs[j]>=m.n)throw Error('Invalid companion cell index.');
        values[pairs[j]]+=pairs[j+1];
      }
    }
    for(const i of m.missing)values[i]=NaN;
    if(vectors.size>=4)vectors.delete(vectors.keys().next().value);
    vectors.set(gene,values);
    return values;
  }
  function blocks(region,bounds) {
    return points.filter(b=>b.region===region&&b.bounds[0]<=bounds[2]&&b.bounds[2]>=bounds[0]&&b.bounds[1]<=bounds[3]&&b.bounds[3]>=bounds[1]);
  }
  async function loadPoints(selected,gene,active=()=>true){
    const result=[];
    for(let i=0;i<selected.length&&active();i+=12){
      const batch=await Promise.all(selected.slice(i,i+12).map(b=>records(b,gene,16)));
      result.push(...batch.filter(b=>b.byteLength).map(b=>new DataView(b)));
    }
    return result;
  }
  let queries;
  return {queryPoints(q){queries??=pointQueries(file);return queries.query(q)},close(){queries?.close()},version:m.version, names:m.genes, targets:m.targets, units:'counts',measured:true,missing:m.missing.length,
    totalPoints:points.reduce((n,b)=>n+b.records,0),compartments:m.compartments,read,blocks,loadPoints};
}
