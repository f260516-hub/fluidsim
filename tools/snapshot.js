// Runs a scene headlessly and saves the dye field as a PNG (used for the README pictures).
//   node tools/snapshot.js tunnel 400 docs/tunnel.png
import fs from 'node:fs';
import { Fluid } from '../src/fluid.js';
import { encodePNG } from './png.js';

const [scene = 'tunnel', steps = '400', out = `docs/${scene}.png`] = process.argv.slice(2);
const N = 160;
const f = new Fluid(N, { vorticity: scene === 'smoke' ? 0.5 : 4, iterations: 16, buoyancy: scene === 'smoke' ? 3 : 0, inflow: scene === 'tunnel' ? 0.35 : 0 });
if (scene === 'tunnel') f.addSolidCircle(N * 0.22, N * 0.5 + 1.3, N * 0.07); // slightly off-centre so the wake starts to oscillate
for (let s = 0; s < Number(steps); s++) {
  if (scene === 'tunnel') for (let k = 0; k < 7; k++) f.splat(2, N * (0.2 + k * 0.1), 0, 0, k % 2 ? [0.15, 0.5, 0.9] : [0.95, 0.4, 0.2], N / 64);
  else { f.splat(N * 0.35, N * 0.92, Math.sin(s / 40) * 0.4, -0.5, [0.55, 0.5, 0.45], N / 26); f.splat(N * 0.65, N * 0.92, Math.cos(s / 50) * 0.4, -0.5, [0.3, 0.45, 0.7], N / 26); }
  f.step(0.1);
}
const S = 2, W = N * S, rgb = new Uint8Array(W * W * 3);
for (let y = 0; y < W; y++) for (let x = 0; x < W; x++) {
  const k = f.IX(Math.floor(x / S) + 1, Math.floor(y / S) + 1), o = (y * W + x) * 3;
  if (f.solid[k]) { rgb[o] = 70; rgb[o + 1] = 76; rgb[o + 2] = 92; continue; }
  for (let c = 0; c < 3; c++) rgb[o + c] = 255 * (1 - Math.exp(-f.dens[c][k] * 1.4));
}
fs.writeFileSync(out, encodePNG(W, W, rgb));
console.log(`wrote ${out}`);
