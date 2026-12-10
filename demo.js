// A deterministic, synthetic renal cortex field. All geometry and measurements
// are generated locally. Array offsets identify the same cell in both views.
const WIDTH = 720;
const HEIGHT = 530;
const TYPES = ['Proximal tubule', 'Distal tubule', 'Endothelial', 'Podocyte', 'Stromal', 'Immune'];
const EMBEDDINGS = ['UMAP', 'PCA'];
const FIELDS = ['Cell type', 'Compartment', 'RNA counts', 'Cell area', 'Cell ID'];

function generator(seed) {
  return () => {
    seed = (Math.imul(1664525, seed) + 1013904223) >>> 0;
    return seed / 4294967296;
  };
}

function buildExample() {
  const random = generator(11607);
  const range = (a, b) => a + random() * (b - a);
  const tau = Math.PI * 2;
  const normal = () => Math.sqrt(-2 * Math.log(1 - random())) * Math.cos(tau * random());
  const centers = [], polygons = [], types = [], compartments = [], areas = [], counts = [];
  const tubules = [], glomeruli = [], nuclei = [];
  const glomSites = [[192, 176, 65], [514, 359, 62]];
  const compartmentsByName = ['Tubular', 'Glomerular', 'Interstitial'];

  function addCell(points, type, compartment, angle = 0) {
    let x = 0, y = 0, signedArea = 0;
    const n = points.length;
    for (let i = 0; i < n; i += 2) {
      x += points[i]; y += points[i + 1];
      const j = (i + 2) % n;
      signedArea += points[i] * points[j + 1] - points[j] * points[i + 1];
    }
    x /= n / 2; y /= n / 2;
    if (x < 0 || x > WIDTH || y < 0 || y > HEIGHT) return;
    const area = Math.abs(signedArea) * 0.5;
    centers.push(x, y);
    polygons.push(points);
    types.push(type);
    compartments.push(compartment);
    areas.push(Math.round(area));
    counts.push(Math.max(15, Math.round(Math.exp(6.6 + 0.38 * normal()) * (0.7 + area / 250))));
    nuclei.push([x + range(-1, 1), y + range(-1, 1), range(1.4, 2.3), range(2.4, 3.1), angle, random()]);
  }

  function cellDisk(x, y, rx, ry, angle) {
    const points = [];
    const sides = 8;
    for (let k = 0; k < sides; k++) {
      const t = k / sides * tau, r = range(0.86, 1.08);
      const dx = r * rx * Math.cos(t), dy = r * ry * Math.sin(t);
      points.push(x + Math.cos(angle) * dx - Math.sin(angle) * dy,
        y + Math.sin(angle) * dx + Math.cos(angle) * dy);
    }
    return points;
  }

  // Glomerular tufts within Bowman's space, with a narrow parietal rim.
  for (const [cx, cy, radius] of glomSites) {
    const texture = [];
    for (let i = 0; i < 180; i++) {
      const t = range(0, tau), r = Math.sqrt(random()) * radius * 0.77;
      texture.push([cx + r * Math.cos(t), cy + r * Math.sin(t) * 0.84, range(2, 5)]);
    }
    glomeruli.push({cx, cy, radius, texture});
    for (let row = -7; row <= 7; row++) {
      for (let col = -8; col <= 8; col++) {
        const x = (col + (row & 1) / 2) * 7.2 + range(-1.2, 1.2);
        const y = row * 6.6 + range(-1.2, 1.2);
        const r = Math.hypot(x, y / 0.84) / radius;
        if (r > 0.80 + 0.045 * Math.sin(5 * Math.atan2(y, x)) || random() < 0.10) continue;
        const type = r > 0.61 ? 3 : random() < 0.84 ? 2 : 4;
        addCell(cellDisk(cx + x, cy + y, 3.8, 3.5, range(0, tau)), type, 1);
      }
    }
  }

  // Randomly packed tubular cross sections with cells wrapping each lumen.
  for (let trial = 0; trial < 9500; trial++) {
    const cx = range(-12, WIDTH + 12), cy = range(-10, HEIGHT + 10);
    const rx = range(trial < 1500 ? 24 : 16, trial < 1500 ? 47 : 31);
    const ry = rx * range(0.56, 0.88), angle = range(0, Math.PI);
    if (glomSites.some(([x, y, r]) => Math.hypot(cx - x, (cy - y) / 0.9) < r + rx)) continue;
    const ellipseRadius = (a, b, orientation, direction) =>
      1 / Math.hypot(Math.cos(direction - orientation) / a, Math.sin(direction - orientation) / b);
    if (tubules.some(other => {
      const dx = cx - other.cx, dy = cy - other.cy, direction = Math.atan2(dy, dx);
      return Math.hypot(dx, dy) < ellipseRadius(rx, ry, angle, direction)
        + ellipseRadius(other.rx, other.ry, other.angle, direction) + 5;
    })) continue;
    const type = random() < 0.68 ? 0 : 1;
    const phase = range(0, tau), lumen = type === 0 ? range(0.20, 0.43) : range(0.43, 0.62);
    function point(t, fraction) {
      const r = fraction * (1 + 0.06 * Math.sin(t * 3 + phase) + 0.03 * Math.sin(t * 5 - phase));
      const x = rx * r * Math.cos(t), y = ry * r * Math.sin(t);
      return [cx + Math.cos(angle) * x - Math.sin(angle) * y, cy + Math.sin(angle) * x + Math.cos(angle) * y];
    }
    const contour = fraction => Array.from({length: 64}, (_, i) => point(i * tau / 64, fraction)).flat();
    tubules.push({cx, cy, rx, ry, angle, type, outer: contour(1.03), inner: contour(lumen)});
    const numCells = Math.max(8, Math.round((rx + ry) * 0.32));
    const breaks = Array.from({length: numCells}, (_, i) => (i + range(-0.18, 0.18)) * tau / numCells);
    for (let i = 0; i < numCells; i++) {
      const a = breaks[i], b = i + 1 === numCells ? breaks[0] + tau : breaks[i + 1], m = (a + b) / 2;
      addCell([...point(a, lumen), ...point(a, 1), ...point(m, 1), ...point(b, 1),
        ...point(b, lumen), ...point(m, lumen)], type, 0, angle + m);
    }
  }

  // Small interstitial cells in the space between tubular profiles.
  for (let i = 0; i < 1800; i++) {
    const x = range(0, WIDTH), y = range(0, HEIGHT);
    if (glomSites.some(([cx, cy, r]) => Math.hypot(x - cx, (y - cy) / 0.86) < r + 3)) continue;
    if (tubules.some(t => {
      const dx = x - t.cx, dy = y - t.cy;
      const u = dx * Math.cos(t.angle) + dy * Math.sin(t.angle);
      const v = -dx * Math.sin(t.angle) + dy * Math.cos(t.angle);
      return Math.hypot(u / (t.rx + 3), v / (t.ry + 3)) < 1.03;
    })) continue;
    const type = random() < 0.48 ? 4 : random() < 0.5 ? 2 : 5;
    const angle = range(0, Math.PI);
    addCell(cellDisk(x, y, type === 5 ? 3.1 : 5.5, 2.5, angle), type, 2, angle);
  }

  const spatial = Float32Array.from(centers);
  const umap = new Float32Array(centers.length), pca = new Float32Array(centers.length);
  const clusters = [[-3.7, 1.15, 1.4, 0.64, -0.65], [0.3, 3.3, 1.0, 0.48, 0.30],
    [2.8, -0.45, 1.15, 0.45, 0.95], [4.1, 2.0, 0.72, 0.43, -0.47],
    [-0.4, -2.5, 1.0, 0.55, -0.12], [-3.4, -2.55, 0.59, 0.39, 0.35]];
  for (let i = 0; i < types.length; i++) {
    const [cx, cy, sx, sy, angle] = clusters[types[i]];
    const a = normal(), b = normal();
    const u = sx * a, v = sy * b + 0.20 * (a * a - 1) + 0.16 * Math.sin(3 * a);
    umap[2 * i] = cx + u * Math.cos(angle) - v * Math.sin(angle);
    umap[2 * i + 1] = cy + u * Math.sin(angle) + v * Math.cos(angle);
    pca[2 * i] = cx * 0.70 + 1.45 * a;
    pca[2 * i + 1] = cy * 0.72 + 1.15 * b + 0.24 * a;
  }

  const columns = [
    {values: Uint8Array.from(types), categories: TYPES},
    {values: Uint8Array.from(compartments), categories: compartmentsByName},
    {values: Uint32Array.from(counts)}, {values: Uint16Array.from(areas)},
    {values: Uint32Array.from(types, (_, i) => i + 1)}
  ];
  return {name: 'Kidney cortex', n: types.length, fields: FIELDS, embeddings: EMBEDDINGS, spatial, polygons,
    async getColumn(name) {
      const i = FIELDS.indexOf(name);
      if (i < 0) throw new Error('Unknown example metadata field.');
      return columns[i];
    },
    async getEmbedding(key) {
      if (!EMBEDDINGS.includes(key)) throw new Error('Unknown example embedding.');
      return key === 'UMAP' ? umap : pca;
    },
    drawDemoImage: createMorphologyRenderer(tubules, glomeruli, nuclei)};
}

function createMorphologyRenderer(tubules, glomeruli, nuclei) {
  let bitmap;
  return ctx => {
    if (bitmap) { ctx.drawImage(bitmap, 0, 0, WIDTH, HEIGHT); return; }
    bitmap = document.createElement('canvas');
    bitmap.width = WIDTH * 2; bitmap.height = HEIGHT * 2;
    const pen = bitmap.getContext('2d');
    pen.scale(2, 2);
    pen.fillStyle = '#efcfda'; pen.fillRect(0, 0, WIDTH, HEIGHT);
    function patch(points, fill, stroke) {
      pen.beginPath(); pen.moveTo(points[0], points[1]);
      for (let i = 2; i < points.length; i += 2) pen.lineTo(points[i], points[i + 1]);
      pen.closePath(); pen.fillStyle = fill; pen.fill();
      pen.strokeStyle = stroke; pen.lineWidth = 0.95; pen.stroke();
    }
    function oval(cx, cy, rx, ry, angle, fill) {
      pen.beginPath(); pen.ellipse(cx, cy, rx, ry, angle, 0, Math.PI * 2);
      pen.fillStyle = fill; pen.fill();
    }
    for (const t of tubules) {
      patch(t.outer, t.type === 0 ? '#dca2bc' : '#e3b6ca', '#b984a2');
      patch(t.inner, '#fbebee', '#e3bfcd');
    }
    for (const {cx, cy, radius, texture} of glomeruli) {
      oval(cx, cy, radius, radius * 0.85, 0, '#c490a9');
      oval(cx, cy, radius - 2, radius * 0.85 - 2, 0, '#faeaf0');
      oval(cx, cy, radius * 0.81, radius * 0.70, 0, '#d9a7bb');
      for (const [x, y, r] of texture) oval(x, y, r, r * 0.7, 0, '#f4dce4');
    }
    for (const [x, y, rx, ry, angle, shade] of nuclei)
      oval(x, y, rx, ry, angle, shade > 0.5 ? '#896b9a' : '#9b779f');
    ctx.drawImage(bitmap, 0, 0, WIDTH, HEIGHT);
  };
}

let example;
export function demo() { return example ??= buildExample(); }
export function drawDemoImage(ctx) { demo().drawDemoImage(ctx); }
