// A narrow GeoParquet reader for SpatialData's flat WKB and instance-ID columns.
// Other encodings fail explicitly so a partial segmentation is never presented.
const utf8 = new TextDecoder();
class Cursor {
  constructor(bytes, at = 0) {
    this.bytes = bytes;
    this.view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    this.at = at;
  }
  byte() {
    if (this.at >= this.bytes.length) throw Error('Incomplete polygon file.');
    return this.bytes[this.at++];
  }
  varint() {
    let n = 0, scale = 1;
    for (let i = 0; i < 10; i++, scale *= 128) {
      const b = this.byte(); n += (b & 127) * scale;
      if (b < 128) return n;
    }
    throw Error('Invalid Parquet integer.');
  }
  slice(n) {
    if (n < 0 || n > this.bytes.length - this.at) throw Error('Incomplete Parquet block.');
    this.at += n;
    return this.bytes.subarray(this.at - n, this.at);
  }
  int32() { const n = this.view.getUint32(this.at, true); this.at += 4; return n; }
  value(type) {
    switch (type) {
      case 1: return true;
      case 2: return false;
      case 3: return this.byte();
      case 4: case 5: case 6: { const n = this.varint(); return n % 2 ? -(n + 1) / 2 : n / 2; }
      case 7: this.slice(8); return null;
      case 8: return this.slice(this.varint());
      case 9: case 10: {
        const b = this.byte(), n = b >> 4 === 15 ? this.varint() : b >> 4;
        return Array.from({length: n}, () => this.value(b & 15));
      }
      case 12: {
        const fields = {}; let id = 0, header;
        while ((header = this.byte())) {
          id = header >> 4 ? id + (header >> 4) : this.value(4);
          fields[id] = this.value(header & 15);
        }
        return fields;
      }
      default: throw Error('Unsupported GeoParquet metadata type.');
    }
  }
}
function snappy(bytes, expected) {
  const src = new Cursor(bytes);
  if (src.varint() !== expected) throw Error('Invalid Snappy page length.');
  const out = new Uint8Array(expected);
  let pos = 0;
  while (pos < expected) {
    const b = src.byte(), type = b & 3;
    if (type === 0) {
      let length = b >> 2;
      if (length >= 60) {
        const count = length - 59; length = 0;
        for (let i = 0; i < count; i++) length += src.byte() * 256 ** i;
      }
      out.set(src.slice(length + 1), pos); pos += length + 1;
    } else {
      let length = (b >> 2) + 1, offset;
      if (type === 1) { length = ((b >> 2) & 7) + 4; offset = ((b & 224) << 3) + src.byte(); }
      else if (type === 2) offset = src.byte() + (src.byte() << 8);
      else offset = src.int32();
      if (!offset || offset > pos || pos + length > expected) throw Error('Invalid Snappy copy.');
      for (let i = 0; i < length; i++, pos++) out[pos] = out[pos - offset];
    }
  }
  return out;
}
function unpack(src, width, count) {
  const values = new Uint32Array(count); let at = 0;
  while (at < count) {
    const header = src.varint(), run = Math.floor(header / 2);
    if (!run) throw Error('Invalid Parquet run.');
    if (header & 1) {
      const bits = src.slice(run * width); let bit = 0;
      for (let i = 0; i < run * 8 && at < count; i++, at++) {
        for (let k = 0; k < width; k++, bit++) values[at] += ((bits[bit >> 3] >> (bit & 7)) & 1) * 2 ** k;
      }
    } else {
      let value = 0;
      for (let i = 0; i < Math.ceil(width / 8); i++) value += src.byte() * 256 ** i;
      const end = Math.min(count, at + run); values.fill(value, at, end); at = end;
    }
  }
  return values;
}
function plain(src, type) {
  if (type === 6) return src.slice(src.int32());
  if (type === 1) { const n = src.view.getInt32(src.at, true); src.at += 4; return n; }
  if (type === 2) { const n = src.view.getBigInt64(src.at, true); src.at += 8; return n.toString(); }
  throw Error('Unsupported shape index encoding.');
}
function readColumn(bytes, meta, optional) {
  const reader = new Cursor(bytes, meta[11] ?? meta[9]);
  const result = []; let dict = [];
  while (result.length < meta[5]) {
    const page = reader.value(12), raw = reader.slice(page[3]);
    if (![0,1].includes(meta[4])) throw Error('The shape reader supports Snappy and uncompressed Parquet.');
    const data = new Cursor(meta[4] === 1 ? snappy(raw, page[2]) : raw);
    if (page[1] === 2) {
      dict = Array.from({length:page[7][1]}, () => plain(data, meta[1])); continue;
    }
    if (page[1] !== 0) throw Error('Unsupported GeoParquet page version.');
    const {1:count, 2:encoding} = page[5];
    const defined = optional ? unpack(new Cursor(data.slice(data.int32())), 1, count) : null;
    const n = defined ? defined.reduce((a,b) => a+b,0) : count;
    if (![0,2,8].includes(encoding)) throw Error('Unsupported GeoParquet page encoding.');
    const ids = encoding && n ? unpack(data, data.byte(), n) : null;
    let i = 0;
    for (let row = 0; row < count; row++) {
      result.push(defined && !defined[row] ? null : ids ? dict[ids[i++]] : plain(data, meta[1]));
    }
  }
  return result;
}
export function readShapes(input) {
  const bytes = new Uint8Array(input.buffer || input, input.byteOffset || 0, input.byteLength);
  if (utf8.decode(bytes.subarray(-4)) !== 'PAR1') throw Error('Invalid shape file.');
  const at = bytes.length - 8;
  const footer = new Cursor(bytes, at - new Cursor(bytes, at).int32()).value(12);
  const metadata = Object.fromEntries((footer[5] || []).map(e => [utf8.decode(e[1]), utf8.decode(e[2])]));
  const geometry = JSON.parse(metadata.geo || '{}').primary_column || 'geometry';
  const index = JSON.parse(metadata.pandas || '{}').index_columns?.[0];
  const optional = new Map(footer[2].map(s => [utf8.decode(s[4]),s[3] === 1]));
  const rows = [];
  for (const group of footer[4]) {
    const columns = Object.fromEntries(group[1].map(c => [utf8.decode(c[3][3][0]),c[3]]));
    if (!columns[geometry]) throw Error('Missing WKB geometry in segmentation file.');
    const polys = readColumn(bytes, columns[geometry], optional.get(geometry));
    const ids = columns[index] ? readColumn(bytes, columns[index], optional.get(index)) : null;
    for (let i = 0; i < polys.length; i++) {
      const id = ids ? ids[i] : (index?.start || 0) + rows.length * (index?.step ?? 1);
      rows.push({id: id instanceof Uint8Array ? utf8.decode(id) : String(id), geometry: polys[i]});
    }
  }
  return rows;
}
export function polygonRings(bytes) {
  if (!bytes) return [];
  const src = new Cursor(bytes), rings = [];
  function read() {
    const le = src.byte() === 1;
    function uint() { const v = src.view.getUint32(src.at,le); src.at+=4; return v; }
    const type = uint();
    if (type === 6) { const n = uint(); for (let j=0;j<n;j++) read(); return; }
    if (type !== 3) throw Error('Only two-dimensional polygon and multipolygon boundaries are supported.');
    const count = uint();
    for (let r=0;r<count;r++) {
      const n = uint(), ring = new Float64Array(n*2);
      for (let j=0;j<ring.length;j++) { ring[j] = src.view.getFloat64(src.at,le); src.at+=8; }
      if (n) rings.push(ring);
    }
  }
  read(); return rings;
}

// Parquet primitives shared with the transcript reader.
export const parquetParts={Cursor,snappy,unpack};
