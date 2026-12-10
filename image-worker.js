// Background work: decode one stored image block ready to draw (laid out as channel, row, column,
// or row, column for labels), or regroup part of an expression matrix by gene.
let runtime;
async function zstd(bytes, job) {
  runtime ??= (async () => {
    importScripts(job.exec);
    const go = new self.Go();
    const response = await fetch(job.wasm);
    if (!response.ok) throw Error('Could not load the local Zstandard decoder.');
    const {instance} = await WebAssembly.instantiate(await response.arrayBuffer(), go.importObject);
    void go.run(instance);
  })();
  await runtime;
  const result = self.spatialDecodeZstd(bytes);
  if (typeof result === 'string') throw Error('Invalid Zstandard data: ' + result);
  return result;
}
const Types = {uint8:Uint8Array,int8:Int8Array,uint16:Uint16Array,int16:Int16Array,uint32:Uint32Array,int32:Int32Array,float32:Float32Array,float64:Float64Array};

// Display range from the pixels themselves when the study records none: background to near-brightest.
function autoWindow(px, start, count) {
  const step = Math.max(1, Math.floor(count / 120000)), sample = [];
  for (let i = start; i < start + count; i += step) sample.push(px[i]);
  sample.sort((a, b) => a - b);
  const at = p => sample[Math.min(sample.length - 1, Math.floor(p * sample.length))];
  const low = at(.25), high = at(.999);
  return high > low ? [low, high] : [low, low + 1];
}

onmessage = async ({data}) => {
  if (data.reply) { const waiting = reads.get(data.reply); reads.delete(data.reply); data.error ? waiting?.reject(Error(data.error)) : waiting?.resolve(data.buffer); return; }
  const {id, job} = data; currentJob = id;
  try {
    if (job.kind === 'csr') { const {counts, buffer} = await regroup(job); postMessage({id, counts, buffer}, [counts.buffer, buffer]); return; }
    let bytes = new Uint8Array(job.buffer);
    for (const codec of job.codecs.slice().reverse()) {
      if (codec.name === 'zstd') bytes = await zstd(bytes, job);
      else if (codec.name === 'gzip' || codec.name === 'zlib') {
        const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream(codec.name === 'gzip' ? 'gzip' : 'deflate'));
        bytes = new Uint8Array(await new Response(stream).arrayBuffer());
      } else if (codec.name !== 'bytes' || codec.configuration?.endian === 'big') throw Error('Unsupported image codec.');
    }
    const Type = Types[job.dtype], size = Type.BYTES_PER_ELEMENT;
    if (bytes.byteOffset % size) bytes = bytes.slice();
    const px = new Type(bytes.buffer, bytes.byteOffset, Math.floor(bytes.byteLength / size));
    const {width, height, planes, label, reduction:r} = job, plane = width * height;
    if (px.length < plane * planes) throw Error('Image block is shorter than its declared shape.');
    const mix = job.mix || null;
    const list = label ? [0] : mix ? mix.map(m => m.c) : job.channel != null ? [job.channel] : Array.from({length:Math.min(3, planes)}, (_, i) => i);
    const windows = {...(job.windows || {})};
    if (!label) for (const c of list) windows[c] ??= autoWindow(px, c * plane, plane);
    const W = Math.ceil(job.validWidth / r), H = Math.ceil(job.validHeight / r), out = new Uint8ClampedArray(W * H * 4);
    // Reduced tiles average a few pixels of each block so thin structures do not flicker.
    const offsets = r > 1 ? [0, r >> 1] : [0];
    if (label) {
      for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) {
        const v = Number(px[j * r * width + i * r]), o = 4 * (j * W + i);
        out[o] = v * 37 % 211 + 44; out[o + 1] = v * 67 % 211 + 44; out[o + 2] = v * 97 % 211 + 44; out[o + 3] = v ? 130 : 0;
      }
    } else {
      const lut = list.map(c => { const [min, max] = windows[c]; return [c * plane, min, 255 / (max - min)]; });
      // Overlay: each channel adds its own colour, scaled by its intensity.
      const tints = mix ? mix.map(m => [1, 3, 5].map(i => parseInt(m.hex.slice(i, i + 2), 16) / 255)) : null;
      for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) {
        const o = 4 * (j * W + i);
        let red = 0, green = 0, blue = 0;
        for (let k = 0; k < lut.length; k++) {
          const [base, min, gain] = lut[k];
          let sum = 0, n = 0;
          for (const dy of offsets) { const y = j * r + dy; if (y >= height) continue;
            for (const dx of offsets) { const x = i * r + dx; if (x >= width) continue; sum += Number(px[base + y * width + x]); n++; } }
          const v = (sum / n - min) * gain;
          if (tints) { const t = Math.max(0, Math.min(255, v)); red += t * tints[k][0]; green += t * tints[k][1]; blue += t * tints[k][2]; }
          else if (lut.length === 1) out[o] = out[o + 1] = out[o + 2] = v; else out[o + k] = v;
        }
        if (tints) { out[o] = red; out[o + 1] = green; out[o + 2] = blue; }
        out[o + 3] = 255;
      }
    }
    const image = new ImageData(out, W, H);
    let blob = null;
    if (job.keep) {
      const canvas = new OffscreenCanvas(W, H); canvas.getContext('2d').putImageData(image, 0, 0);
      blob = await canvas.convertToBlob(label ? {type:'image/png'} : {type:'image/webp', quality:.92});
    }
    const bitmap = await createImageBitmap(image);
    postMessage({id, bitmap, blob, windows}, [bitmap]);
  } catch (error) {
    postMessage({id, error:error.message || String(error)});
  }
};

// ---- Gene index preparation: regroup one stretch of a cell-major sparse matrix by gene. ----
async function unpack(bytes, codecs, job) {
  for (const codec of codecs.slice().reverse()) {
    if (codec.name === 'zstd') bytes = await zstd(bytes, job);
    else if (codec.name === 'gzip' || codec.name === 'zlib') {
      const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream(codec.name === 'gzip' ? 'gzip' : 'deflate'));
      bytes = new Uint8Array(await new Response(stream).arrayBuffer());
    }
  }
  return bytes;
}
// Bytes come from the page: it holds the study's files and reads them on request.
const reads = new Map(); let readSeq = 0, currentJob = 0;
function slice(source, start, length) {
  return new Promise((resolve, reject) => {
    const rid = ++readSeq; reads.set(rid, {resolve, reject});
    postMessage({id:currentJob, read:{rid, file:source.id, start, length}});
  }).then(buffer => {
    if (buffer.byteLength !== length) throw Error('Incomplete read from the study.');
    return new Uint8Array(buffer);
  });
}
const tail = (source, length) => slice(source, source.size - length, length);
const shardIndexes = new Map();
function shardIndex(spec, s) {
  const source = spec.files[s], key = source.id + '|' + source.size + '|' + spec.inner;
  if (!shardIndexes.has(key)) shardIndexes.set(key, (async () => {
    const entries = spec.shardSize / spec.inner, size = entries * 16 + (spec.crc ? 4 : 0);
    const bytes = spec.atEnd ? await tail(source, size) : await slice(source, 0, size);
    return new DataView(bytes.buffer, bytes.byteOffset, entries * 16);
  })());
  return shardIndexes.get(key);
}
// Entries [a, b) of a one-dimensional sharded array, whatever its chunking.
async function readSpan(spec, a, b, job) {
  const Type = Types[spec.dtype], out = new Type(b - a), size = Type.BYTES_PER_ELEMENT, perShard = spec.shardSize / spec.inner;
  const first = Math.floor(a / spec.inner), last = Math.ceil(b / spec.inner) - 1;
  for (let c = first; c <= last;) {
    const s = Math.floor(c / perShard), stop = Math.min(last, (s + 1) * perShard - 1), source = spec.files[s];
    if (!source) { c = stop + 1; continue; }
    const index = await shardIndex(spec, s), wanted = [];
    for (let k = c; k <= stop; k++) {
      const j = k - s * perShard, start = index.getBigUint64(j * 16, true), length = index.getBigUint64(j * 16 + 8, true);
      if (start === 0xffffffffffffffffn && length === start) continue;
      wanted.push({p:k * spec.inner, start:Number(start), length:Number(length)});
    }
    if (wanted.length) {
      // Neighbouring inner chunks sit side by side in the shard, so one request usually covers them all.
      const low = Math.min(...wanted.map(w => w.start)), high = Math.max(...wanted.map(w => w.start + w.length));
      const sum = wanted.reduce((n, w) => n + w.length, 0), joined = high - low <= sum * 1.5 ? await slice(source, low, high - low) : null;
      for (const w of wanted) {
        const packed = joined ? joined.subarray(w.start - low, w.start - low + w.length) : await slice(source, w.start, w.length);
        let bytes = await unpack(packed, spec.codecs, job);
        if (bytes.byteOffset % size) bytes = bytes.slice();
        const chunk = new Type(bytes.buffer, bytes.byteOffset, Math.floor(bytes.byteLength / size));
        const from = Math.max(a, w.p), to = Math.min(b, w.p + chunk.length);
        if (to > from) out.set(chunk.subarray(from - w.p, to - w.p), from - a);
      }
    }
    c = stop + 1;
  }
  return out;
}
async function regroup(job) {
  const {a, b, pointers, genes} = job, n = pointers.length - 1, size = b - a;
  const [indices, amounts] = await Promise.all([readSpan(job.indices, a, b, job), readSpan(job.data, a, b, job)]);
  const counts = new Uint32Array(genes);
  for (let i = 0; i < size; i++) { const g = indices[i]; if (g < 0 || g >= genes) throw Error('Matrix column outside the gene list.'); counts[g]++; }
  // Layout per gene: its cell rows, then its values, so one slice returns both.
  const starts = new Float64Array(genes); let at = 0;
  for (let g = 0; g < genes; g++) { starts[g] = at; at += counts[g]; }
  const buffer = new ArrayBuffer(size * 8), rows = new Uint32Array(buffer), values = new Float32Array(buffer), filled = new Uint32Array(genes);
  let low = 0, high = n;
  while (low < high) { const mid = (low + high + 1) >> 1; if (pointers[mid] <= a) low = mid; else high = mid - 1; }
  let row = low;
  for (let i = 0; i < size; i++) {
    while (row + 1 < n && pointers[row + 1] <= a + i) row++;
    const g = indices[i], slot = starts[g] * 2 + filled[g]++;
    rows[slot] = row; values[slot + counts[g]] = amounts[i];
  }
  return {counts, buffer};
}
