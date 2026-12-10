// Files are resolved relative to the selected study. No local content leaves the browser.
const decoder = new TextDecoder();
const product = shape => shape.reduce((a, b) => a * b, 1);
const pathJoin = (...parts) => parts.filter(Boolean).join('/');
function memo(cache, key, load) {
  if (!cache.has(key)) cache.set(key, Promise.resolve().then(load).catch(error => {
    cache.delete(key);
    throw error;
  }));
  return cache.get(key);
}

export class LocalStore {
  constructor(name, file, list) {
    this.name = name; this.file = file; this.list = list;
    this.metadata = new Map();
  }
  static fromFiles(files) {
    const entries = new Map(), dirs = new Map();
    let name;
    for (const file of files) {
      const [root, ...parts] = file.webkitRelativePath.split('/');
      name ??= root;
      entries.set(parts.join('/'), file);
      let path = '';
      for (const part of parts.slice(0, -1)) {
        if (!dirs.has(path)) dirs.set(path, new Set());
        dirs.get(path).add(part);
        path = pathJoin(path, part);
      }
    }
    return new LocalStore(name, async path => entries.get(path), async path => [...(dirs.get(path) || [])].sort());
  }
  static fromHandle(root) {
    const dirs = new Map([['', Promise.resolve(root)]]);
    const directory = path => memo(dirs, path, async () => {
      const parts = path.split('/'), leaf = parts.pop();
      return (await directory(parts.join('/'))).getDirectoryHandle(leaf);
    });
    return new LocalStore(root.name, async path => {
      const parts = path.split('/'), leaf = parts.pop();
      try { return await (await (await directory(parts.join('/'))).getFileHandle(leaf)).getFile(); }
      catch (error) { if (error.name !== 'NotFoundError') throw error; }
    }, async path => {
      const names = [];
      try { for await (const item of (await directory(path)).values()) if (item.kind === 'directory') names.push(item.name); }
      catch (error) { if (error.name !== 'NotFoundError') throw error; }
      return names.sort();
    });
  }
  async bytes(path, optional = false) {
    const file = await this.file(path);
    if (!file && optional) return null;
    if (!file) throw Error('Missing study file: ' + path);
    return new Uint8Array(await file.arrayBuffer());
  }
  meta(path) {
    return memo(this.metadata, path, async () => {
      const bytes = await this.bytes(pathJoin(path, 'zarr.json'), true);
      if (!bytes) throw Error('This viewer requires a Zarr v3 SpatialData folder. Missing metadata at ' + (path || 'the study root') + '.');
      return JSON.parse(decoder.decode(bytes));
    });
  }
  array(path) { return readArray(this, path); }
  window(path, origin, shape) { return readArray(this, path, origin, shape); }
}

// Consolidated Zarr metadata provides directory discovery on static HTTP hosts.
export async function publicStore(address) {
  const root = new URL(address);
  if (!['https:', 'http:'].includes(root.protocol) || root.username || root.password || root.search || root.hash)
    throw Error('Enter a direct HTTP(S) study folder URL without credentials, query or fragment.');
  root.pathname = root.pathname.replace(/\/zarr\.json$/, '').replace(/\/?$/, '/');
  const directories = new Map();
  async function request(path, options = {}) {
    const parts = path.split('/');
    if (parts.some(part => !part || part === '.' || part === '..')) throw Error('Invalid study path.');
    const url = new URL(parts.map(encodeURIComponent).join('/'), root);
    let response;
    try { response = await fetch(url, {credentials:'omit', referrerPolicy:'no-referrer', ...options}); }
    catch { throw Error('Cannot reach the public study. Check its URL and the host’s cross-origin access settings.'); }
    if (response.status === 404) return null;
    if (!response.ok) throw Error('Study host returned HTTP ' + response.status + ' for ' + path);
    return response;
  }
  const file = async path => {
    const response = await request(path);
    return response && response.blob();
  };
  const store = new LocalStore(decodeURIComponent(root.pathname.split('/').at(-2)) || root.hostname,
    file, async path => [...(directories.get(path) || [])].sort());
  store.remote = true; store.url = root.href;
  const metadata = await store.meta('');
  const entries = metadata.consolidated_metadata?.metadata;
  if (!entries) throw Error('Public studies require consolidated Zarr v3 metadata at the study root.');
  for (const [path, value] of Object.entries(entries)) {
    const parts = path.split('/'), name = parts.pop(), parent = parts.join('/');
    if (!directories.has(parent)) directories.set(parent, new Set());
    directories.get(parent).add(name);
    store.metadata.set(path, Promise.resolve(value));
  }
  // Read parts of sharded arrays and indexed companions without downloading whole files.
  store.rangeFile = async path => {
    const info = await request(path, {method:'HEAD'});
    if (!info) return null;
    const length = info.headers.get('Content-Length'), size = Number(length);
    if (length === null || !Number.isSafeInteger(size) || size < 0) throw Error('Study host must provide a file size for ' + path);
    return {size, slice(start, end = size) {
      if (start < 0) start = Math.max(0, size + start);
      const arrayBuffer = async () => {
        if (end <= start) return new ArrayBuffer(0);
        const response = await request(path, {headers:{Range:'bytes='+start+'-'+(end-1)}});
        if (response?.status !== 206) {
          await response?.body?.cancel();
          throw Error('Study host must support HTTP byte ranges for ' + path);
        }
        const bytes = await response.arrayBuffer();
        if (bytes.byteLength !== end-start) throw Error('Incomplete byte range for ' + path);
        return bytes;
      };
      return {arrayBuffer, text:async () => decoder.decode(await arrayBuffer())};
    }};
  };
  return store;
}

let zstdReady;
export async function decompressZstd(input) {
  if (!zstdReady) zstdReady = (async () => {
    await import('./vendor/zstd/wasm_exec.js');
    const runtime = new globalThis.Go();
    const response = await fetch(new URL('./vendor/zstd/decode.wasm', import.meta.url));
    if (!response.ok) throw Error('Could not load the local Zstandard decoder.');
    const {instance} = await WebAssembly.instantiate(await response.arrayBuffer(), runtime.importObject);
    void runtime.run(instance);
  })().catch(error => { zstdReady = undefined; throw error; });
  await zstdReady;
  const result = globalThis.spatialDecodeZstd(input);
  if (typeof result === 'string') throw Error('Invalid Zstandard data: ' + result);
  return result;
}

const types = {bool:Uint8Array,int8:Int8Array,uint8:Uint8Array,int16:Int16Array,uint16:Uint16Array,
  int32:Int32Array,uint32:Uint32Array,int64:BigInt64Array,uint64:BigUint64Array,float32:Float32Array,float64:Float64Array,string:Array};
const crcTable = Uint32Array.from({length:256}, (_, value) => {
  for (let i = 0; i < 8; i++) value = (value >>> 1) ^ ((value & 1) ? 0x82f63b78 : 0);
  return value >>> 0;
});
function checkCrc(bytes) {
  let crc = 0xffffffff;
  const body = bytes.subarray(0, -4);
  for (const b of body) crc = (crc >>> 8) ^ crcTable[(crc ^ b) & 255];
  if ((~crc >>> 0) !== new DataView(bytes.buffer, bytes.byteOffset + body.length, 4).getUint32(0, true))
    throw Error('A study chunk failed its checksum.');
  return body;
}
async function decode(bytes, codecs, type) {
  for (const codec of codecs.slice().reverse()) {
    switch (codec.name) {
      case 'zstd': bytes = await decompressZstd(bytes); break;
      case 'gzip': case 'zlib': {
        const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream(codec.name === 'gzip' ? 'gzip' : 'deflate'));
        bytes = new Uint8Array(await new Response(stream).arrayBuffer());
        break;
      }
      case 'crc32c': bytes = checkCrc(bytes); break;
      case 'bytes': {
        if (codec.configuration?.endian === 'big') throw Error('Big-endian arrays are unsupported.');
        break;
      }
      case 'vlen-utf8': {
        const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
        const count = view.getUint32(0, true), strings = new Array(count);
        let offset = 4;
        for (let i = 0; i < count; i++) {
          const size = view.getUint32(offset, true); offset += 4;
          strings[i] = decoder.decode(bytes.subarray(offset, offset + size));
          offset += size;
        }
        return strings;
      }
      default: throw Error('Unsupported Zarr codec: ' + codec.name);
    }
  }
  const Type = types[type];
  if (!Type || Type === Array) throw Error('Unsupported Zarr data type: ' + type);
  const aligned = bytes.byteOffset % Type.BYTES_PER_ELEMENT ? bytes.slice() : bytes;
  return new Type(aligned.buffer, aligned.byteOffset, aligned.byteLength / Type.BYTES_PER_ELEMENT);
}
function coordinates(index, shape) {
  const coord = Array(shape.length);
  for (let axis = shape.length - 1; axis >= 0; axis--) {
    coord[axis] = index % shape[axis]; index = Math.floor(index / shape[axis]);
  }
  return coord;
}
// Copy contiguous scanlines and trim the padding at each array edge.
function place(dest, shape, src, origin, chunkShape) {
  const last = shape.length - 1;
  const start = origin.map(x => Math.max(0, -x));
  const extent = origin.map((x, i) => Math.min(chunkShape[i], shape[i] - x) - start[i]);
  if (extent.some(n => n <= 0)) return;
  const rows = product(extent.slice(0, -1)), width = extent[last];
  const outer = extent.slice(0, -1);
  for (let row = 0; row < rows; row++) {
    // Unit-width embedding columns are common and avoid allocating a slice per cell.
    const indices = last === 1 ? null : coordinates(row, outer);
    let srcOffset = 0, destOffset = 0;
    for (let axis = 0; axis < last; axis++) {
      const pos = start[axis] + (last === 1 ? row : indices[axis]);
      srcOffset = srcOffset * chunkShape[axis] + pos;
      destOffset = destOffset * shape[axis] + origin[axis] + pos;
    }
    srcOffset = srcOffset * chunkShape[last] + start[last];
    destOffset = destOffset * shape[last] + origin[last] + start[last];
    if (width === 1) dest[destOffset] = src[srcOffset];
    else if (dest.set) dest.set(src.subarray(srcOffset, srcOffset + width), destOffset);
    else for (let j = 0; j < width; j++) dest[destOffset + j] = src[srcOffset + j];
  }
}
async function readArray(store, path, offset, requestedShape) {
  const m = await store.meta(path), arrayShape = m.shape;
  if (!arrayShape?.length) throw Error('Expected an array at ' + path);
  offset ??= arrayShape.map(() => 0);
  const shape = requestedShape || arrayShape;
  if (shape.length !== arrayShape.length || offset.length !== shape.length ||
      shape.some((v,i) => !Number.isInteger(v) || v < 0 || !Number.isInteger(offset[i]) || offset[i] < 0 || offset[i] + v > arrayShape[i]))
    throw Error('Invalid array window at ' + path);
  const Type = types[m.data_type];
  if (!Type || !shape || !shape.length) throw Error('Unsupported array at ' + path);
  const total = product(shape), data = new Type(total);
  let fill = m.fill_value;
  if (m.data_type === 'int64' || m.data_type === 'uint64') fill = BigInt(fill ?? 0);
  if (fill || Type === Array) data.fill(fill);
  const chunks = m.chunk_grid.configuration.chunk_shape;
  const first = offset.map((n,i) => Math.floor(n / chunks[i]));
  const grid = shape.map((n,i) => Math.ceil((offset[i]+n) / chunks[i]) - first[i]);
  const sep = m.chunk_key_encoding.configuration?.separator || '/';
  for (let i = 0; i < product(grid); i++) {
    const coord = coordinates(i, grid).map((n,j) => first[j]+n);
    const key = (m.chunk_key_encoding.name === 'default' ? ['c', ...coord] : coord).join(sep);
    const sharding = m.codecs.find(c => c.name === 'sharding_indexed');
    const file = await (sharding && store.rangeFile ? store.rangeFile : store.file)(pathJoin(path, key));
    if (!file) continue;
    const origin = coord.map((n,j) => n * chunks[j] - offset[j]);
    if (!sharding) {
      place(data, shape, await decode(new Uint8Array(await file.arrayBuffer()), m.codecs, m.data_type), origin, chunks);
      continue;
    }
    if (m.codecs.length !== 1) throw Error('Unsupported outer shard codecs.');
    const conf = sharding.configuration, inner = conf.chunk_shape;
    const subgrid = chunks.map((n, j) => n / inner[j]), entries = product(subgrid);
    const crc = conf.index_codecs.some(c => c.name === 'crc32c');
    if (conf.index_codecs.some(c => !['bytes','crc32c'].includes(c.name))) throw Error('Unsupported shard index codec.');
    const size = entries * 16 + (crc ? 4 : 0);
    const index = new Uint8Array(await (conf.index_location === 'start' ? file.slice(0,size) : file.slice(-size)).arrayBuffer());
    if (crc) checkCrc(index);
    const view = new DataView(index.buffer,index.byteOffset,index.byteLength);
    for (let j = 0; j < entries; j++) {
      const start = view.getBigUint64(j*16, true), length = view.getBigUint64(j*16+8, true);
      if (start === 0xffffffffffffffffn && length === start) continue;
      if (start + length > BigInt(file.size)) throw Error('Invalid shard index in ' + path);
      const corner = coordinates(j,subgrid).map((n,k) => origin[k] + n*inner[k]);
      if (corner.some((n,k) => n >= shape[k] || n + inner[k] <= 0)) continue;
      const src = await decode(new Uint8Array(await file.slice(Number(start), Number(start+length)).arrayBuffer()), conf.codecs, m.data_type);
      place(data,shape,src,corner,inner);
    }
  }
  return {data,shape};
}

async function columnAt(store,path) {
  const m = await store.meta(path), enc = m.attributes?.['encoding-type'] || '';
  if (enc === 'categorical') {
    const [codes,labels] = await Promise.all([store.array(path + '/codes'),store.array(path + '/categories')]);
    return {values:codes.data,categories:Array.from(labels.data, String)};
  }
  const nullable = enc.startsWith('nullable-');
  const [{data}, mask] = await Promise.all([store.array(nullable ? path + '/values' : path),nullable ? store.array(path + '/mask') : null]);
  if (Array.isArray(data)) {
    const categories = [], lookup = new Map(), values = new Int32Array(data.length);
    for (let i = 0; i < data.length; i++) {
      if (mask?.data[i]) { values[i] = -1; continue; }
      const value = data[i];
      if (!lookup.has(value)) { lookup.set(value,categories.length); categories.push(value); }
      values[i] = lookup.get(value);
    }
    return {categories,values};
  }
  if (m.data_type === 'bool' || enc === 'nullable-boolean') {
    return {categories:['False','True'],values: mask ? Int8Array.from(data,(v,i) => mask.data[i] ? -1 : v) : data};
  }
  const big = data instanceof BigInt64Array || data instanceof BigUint64Array;
  if (big && data.some(v => v > BigInt(Number.MAX_SAFE_INTEGER) || v < BigInt(Number.MIN_SAFE_INTEGER))) {
    const categories = [], map = new Map();
    const values = Int32Array.from(data,(v,i) => {
      if (mask?.data[i]) return -1;
      if (!map.has(v)) { map.set(v,categories.length); categories.push(String(v)); }
      return map.get(v);
    });
    return {values,categories};
  }
  return {values: big || mask ? Float64Array.from(data,(v,i) => mask?.data[i] ? NaN : Number(v)) : data};
}

export async function openStudy(store,tableName) {
  const tables = await store.list('tables');
  if (!tables.length) throw Error('No observation tables were found in this study.');
  tableName ??= tables.includes('table') ? 'table' : tables[0];
  const tablePath = pathJoin('tables',tableName);
  const [table,obs,obsm] = await Promise.all([store.meta(tablePath),store.meta(tablePath+'/obs'),store.list(tablePath+'/obsm')]);
  const attrs = obs.attributes, indexName = attrs._index;
  const fields = attrs['column-order'] || (await store.list(tablePath+'/obs')).filter(f => f !== indexName);
  const indexPath = tablePath+'/obs/'+indexName;
  let indexMeta = await store.meta(indexPath);
  if (!indexMeta.shape) indexMeta = await store.meta(indexPath + (indexMeta.attributes['encoding-type'] === 'categorical' ? '/codes' : '/values'));
  const n = indexMeta.shape[0], dimensions = {}, embeddingMeta = new Map();
  for (const key of obsm) {
    const meta = await store.meta(tablePath+'/obsm/'+key);
    if (meta.shape?.length !== 2 || meta.shape[0] !== n || meta.shape[1] < 2 || !types[meta.data_type] || meta.data_type === 'string') continue;
    dimensions[key] = meta.shape[1]; embeddingMeta.set(key,meta);
  }
  const columns = new Map();
  const palettes = new Map();
  const getPalette = field => memo(palettes,field,async () => {
    const path=tablePath+'/uns/'+field+'_colors';
    if(!await store.file(path+'/zarr.json'))return null;
    const meta=await store.meta(path);
    if(meta.shape?.length!==1 || meta.data_type!=='string')return null;
    return (await store.array(path)).data;
  });
  let activeKey, activeCoordinates;
  async function getEmbedding(key,dimX=0,dimY=1) {
    if (!embeddingMeta.has(key)) throw Error('No coordinates for ' + key);
    const width = dimensions[key];
    if ([dimX,dimY].some(i => !Number.isInteger(i) || i < 0 || i >= width)) throw Error('Invalid embedding dimension.');
    const selection = JSON.stringify([key,dimX,dimY]);
    if (activeKey === selection) return activeCoordinates;
    activeKey = selection;
    activeCoordinates = (async () => {
      const path = tablePath+'/obsm/'+key;
      if (width === 2 && dimX === 0 && dimY === 1) {
        const prepared=store.startup?.coordinates?.[path];
        if(prepared){
          const raw=await store.file(prepared),Type=types[embeddingMeta.get(key).data_type];
          if(raw&&Type&&raw.size===n*2*Type.BYTES_PER_ELEMENT)return new Type(await raw.arrayBuffer());
        }
        const {data} = await store.array(path);
        if (data instanceof BigInt64Array || data instanceof BigUint64Array) return Float64Array.from(data,Number);
        return data;
      }
      const xy = new Float64Array(n*2);
      if (Math.abs(dimX-dimY) === 1) {
        const {data} = await store.window(path,[0,Math.min(dimX,dimY)],[n,2]);
        if (dimX < dimY && !(data instanceof BigInt64Array || data instanceof BigUint64Array)) return data;
        for (let i=0;i<n;i++) {
          xy[i*2] = Number(data[i*2+Number(dimX>dimY)]);
          xy[i*2+1] = Number(data[i*2+Number(dimY>dimX)]);
        }
      } else {
        const x = await store.window(path,[0,dimX],[n,1]);
        const y = dimX === dimY ? x : await store.window(path,[0,dimY],[n,1]);
        for (let i=0;i<n;i++) { xy[i*2]=Number(x.data[i]); xy[i*2+1]=Number(y.data[i]); }
      }
      return xy;
    })().catch(error => { if (activeKey === selection) activeKey=null; throw error; });
    return activeCoordinates;
  }
  const spatial = embeddingMeta.has('spatial') ? await getEmbedding('spatial') : null;
  const getColumn = field => memo(columns,field,async () => {
    if (!fields.includes(field) && field !== indexName) throw Error('Unknown metadata field ' + field);
    const column = await columnAt(store,tablePath+'/obs/'+field);
    if (column.values.length !== n) throw Error('Metadata rows do not match the observation table.');
    return column;
  });
  let ids;
  return {name:store.name,n,fields,embeddings:[...embeddingMeta.keys()].filter(k => k !== 'spatial'),dimensions,
    spatial,store,tables,tableName,tablePath,regionKey:table.attributes.region_key,instanceKey:table.attributes.instance_key,
    getColumn,getEmbedding,getPalette,async groupingFields(){
      const encoded=await Promise.all(fields.map(async field=>{
        const meta=await store.meta(tablePath+'/obs/'+field);
        return meta.attributes?.['encoding-type']==='categorical';
      }));
      return fields.filter((field,i)=>encoded[i]);
    },async getIds() {
      if(ids)return ids;
      const {values,categories} = await getColumn(indexName);
      ids=Array.from(values,value => categories ? categories[value] ?? '' : String(value));return ids;
    }};
}

// Discover the feature axis and its matrix together. Light exports can retain
// CSR structure after the count values themselves have been removed.
const matrixKeys=['layers/counts','X'];
const matrixCatalogs=new WeakMap();

async function discoverGeneMatrices(study){
  const {store,tablePath,n}=study;
  const optionalMeta=async path=>await store.file(path+'/zarr.json')?store.meta(path):null;
  const matrices=new Map();
  for(const key of matrixKeys){
    const path=tablePath+'/'+key,meta=await optionalMeta(path);
    if(!meta)continue;
    const encoding=meta.attributes?.['encoding-type'];
    const sparse=['csr_matrix','csc_matrix'].includes(encoding);
    const shape=sparse?meta.attributes.shape:meta.shape;
    if(shape?.length!==2||shape[0]!==n)continue;
    const indicesMeta=sparse?await optionalMeta(path+'/indices'):null;
    if(sparse&&(!indicesMeta||!await optionalMeta(path+'/indptr')||!await optionalMeta(path+'/data')))continue;
    matrices.set(key,{path,encoding,sparse,shape,indicesMeta});
  }
  return matrices;
}

function geneMatrixCatalog(study){
  return memo(matrixCatalogs,study,()=>discoverGeneMatrices(study));
}

export async function availableGeneMatrices(study){
  return [...(await geneMatrixCatalog(study)).keys()];
}

export async function geneSource(study,requestedMatrix){
  const {store,tablePath,n}=study;
  const matrices=await geneMatrixCatalog(study);
  const key=requestedMatrix??matrices.keys().next().value;
  if(!matrices.has(key))return null;
  const {path,encoding,sparse,shape,indicesMeta}=matrices.get(key);
  const variable=await store.meta(tablePath+'/var');
  const index=await columnAt(store,tablePath+'/var/'+variable.attributes._index);
  const names=Array.from(index.values,v=>String(index.categories?.[v]??v));
  if(names.length!==shape[1])throw Error('Gene index length differs from the matrix width.');
  const cache=new Map();
  let pointers;
  async function read(gene,progress=()=>{},active=()=>true){
    if(cache.has(gene))return cache.get(gene);
    if(!Number.isInteger(gene)||gene<0||gene>=names.length)throw Error('Unknown gene.');
    const values=new Float64Array(n);
    if(!sparse){
      values.set((await store.window(path,[0,gene],[n,1])).data);
    }else{
      pointers??=(await store.array(path+'/indptr')).data;
      const csr=encoding==='csr_matrix';
      const start=csr?0:Number(pointers[gene]),end=Number(csr?pointers[n]:pointers[gene+1]);
      const inner=indicesMeta.codecs.find(c=>c.name==='sharding_indexed')?.configuration.chunk_shape[0]??indicesMeta.chunk_grid.configuration.chunk_shape[0];
      const block=Math.max(inner,Math.floor(2_000_000/inner)*inner);
      let row=0;
      for(let offset=start;offset<end;offset+=block){
        if(!active())throw Error('Gene selection changed.');
        const size=Math.min(block,end-offset);
        const indices=(await store.window(path+'/indices',[offset],[size])).data;
        let hits=[];
        for(let i=0;i<size;i++)if(!csr||Number(indices[i])===gene)hits.push(i);
        if(hits.length){
          const counts=(await store.window(path+'/data',[offset],[size])).data;
          for(const i of hits){
            if(csr)while(row+1<n&&Number(pointers[row+1])<=offset+i)row++;
            const cell=csr?row:Number(indices[i]);
            values[cell]+=Number(counts[i]);
          }
        }
        progress(Math.round(100*(offset+size-start)/(end-start)));
        await new Promise(resolve=>setTimeout(resolve,0));
      }
    }
    if(cache.size===4)cache.delete(cache.keys().next().value);
    cache.set(gene,values);return values;
  }
  return {names,measured:true,matrix:key,nativePath:encoding==='csr_matrix'?path:null,units:key==='layers/counts'?'counts':'stored expression',read};
}
