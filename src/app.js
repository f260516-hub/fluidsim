import { Fluid } from './fluid.js';

const $ = (id) => document.getElementById(id);
const canvas = $('c'), ctx = canvas.getContext('2d');
let fluid, N, img, off, offCtx, paused = false, hue = 0, frames = 0, lastFps = performance.now();

function setup() {
  N = Number($('res').value);
  const scene = $('scene').value;
  fluid = new Fluid(N, {
    vorticity: Number($('vort').value), viscosity: Number($('visc').value), iterations: 16,
    buoyancy: scene === 'smoke' ? 3 : 0, inflow: scene === 'tunnel' ? 0.35 : 0,
  });
  if (scene === 'tunnel') fluid.addSolidCircle(N * 0.22, N * 0.5 + 1.3, N * 0.07); // slightly off-centre so the wake starts to oscillate
  if (scene === 'smoke') { fluid.vorticity = Math.min(fluid.vorticity, 2); }
  off = document.createElement('canvas'); off.width = N; off.height = N;
  offCtx = off.getContext('2d'); img = offCtx.createImageData(N, N);
}

const hsl = (h) => { const f = (n) => { const k = (n + h / 30) % 12; return 0.5 - 0.5 * Math.max(-1, Math.min(k - 3, 9 - k, 1)); }; return [f(0), f(8), f(4)]; };

function emitters(t) {
  const scene = $('scene').value;
  if (scene === 'smoke') {
    fluid.splat(N * 0.35, N * 0.92, Math.sin(t / 700) * 0.4, -0.5, [0.55, 0.5, 0.45], N / 26);
    fluid.splat(N * 0.65, N * 0.92, Math.cos(t / 900) * 0.4, -0.5, [0.3, 0.45, 0.7], N / 26);
  } else if (scene === 'tunnel') {
    for (let k = 0; k < 7; k++) {
      const y = N * (0.2 + k * 0.1);
      fluid.splat(2, y, 0, 0, k % 2 ? [0.15, 0.5, 0.9] : [0.95, 0.4, 0.2], N / 64);
    }
  }
}

function render() {
  const d = img.data, dens = fluid.dens, W = N + 2;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const k = (i + 1) + W * (j + 1), o = (j * N + i) * 4;
    if (fluid.solid[k]) { d[o] = 70; d[o + 1] = 76; d[o + 2] = 92; d[o + 3] = 255; continue; }
    // Simple tone mapping so dense dye saturates smoothly instead of clipping.
    d[o] = 255 * (1 - Math.exp(-dens[0][k] * 1.4));
    d[o + 1] = 255 * (1 - Math.exp(-dens[1][k] * 1.4));
    d[o + 2] = 255 * (1 - Math.exp(-dens[2][k] * 1.4));
    d[o + 3] = 255;
  }
  offCtx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(off, 0, 0, canvas.width, canvas.height);
  if ($('arrows').checked) {
    ctx.strokeStyle = 'rgba(255,255,255,.55)'; ctx.lineWidth = 1;
    const step = Math.max(4, Math.round(N / 24)), sc = canvas.width / N;
    ctx.beginPath();
    for (let j = step / 2; j < N; j += step) for (let i = step / 2; i < N; i += step) {
      const k = (Math.floor(i) + 1) + W * (Math.floor(j) + 1);
      const x = i * sc, y = j * sc;
      ctx.moveTo(x, y); ctx.lineTo(x + fluid.u[k] * sc * 40, y + fluid.v[k] * sc * 40);
    }
    ctx.stroke();
  }
}

function loop(t) {
  if (!paused) { emitters(t); fluid.step(0.1); }
  render();
  frames++;
  if (t - lastFps > 1000) { $('fps').textContent = `${Math.round(frames * 1000 / (t - lastFps))} frames per second on a ${N} × ${N} grid`; frames = 0; lastFps = t; }
  requestAnimationFrame(loop);
}

// Pointer input
let last = null;
function gridPos(e) { const r = canvas.getBoundingClientRect(); return { x: ((e.clientX - r.left) / r.width) * N + 1, y: ((e.clientY - r.top) / r.height) * N + 1 }; }
canvas.addEventListener('pointerdown', (e) => { canvas.setPointerCapture(e.pointerId); last = gridPos(e); hue = (hue + 47) % 360; });
canvas.addEventListener('pointermove', (e) => {
  if (!last) return;
  const p = gridPos(e);
  if ($('tool').value === 'wall') {
    fluid.addSolidCircle(p.x, p.y, Math.max(1.5, N / 60));
  } else {
    const dx = p.x - last.x, dy = p.y - last.y;
    fluid.splat(p.x, p.y, dx * 0.6, dy * 0.6, hsl(hue).map((c) => c * 2.2), Math.max(2.5, N / 28));
  }
  last = p;
});
window.addEventListener('pointerup', () => { last = null; });

$('scene').onchange = setup; $('res').onchange = setup; $('clear').onclick = setup;
$('vort').oninput = () => { fluid.vorticity = Number($('vort').value); };
$('visc').oninput = () => { fluid.viscosity = Number($('visc').value); };
$('pause').onclick = () => { paused = !paused; $('pause').textContent = paused ? 'Resume' : 'Pause'; };

setup();
requestAnimationFrame(loop);
