import { test } from 'node:test';
import assert from 'node:assert/strict';
import { Fluid } from '../src/fluid.js';

// A smooth random field: a few low-frequency sine modes with random amplitudes.
function randomVelocity(f, seed = 1) {
  let s = seed; const r = () => { s = (s * 16807) % 2147483647; return s / 2147483647 - 0.5; };
  const modes = Array.from({ length: 6 }, () => [1 + Math.floor((r() + 0.5) * 3), 1 + Math.floor((r() + 0.5) * 3), r(), r()]);
  for (let j = 0; j <= f.N + 1; j++) for (let i = 0; i <= f.N + 1; i++) {
    const x = i / f.N, y = j / f.N, k = f.IX(i, j);
    for (const [a, b, A, B] of modes) { f.u[k] += A * Math.sin(Math.PI * a * x) * Math.cos(Math.PI * b * y); f.v[k] += B * Math.cos(Math.PI * a * x) * Math.sin(Math.PI * b * y); }
  }
}

test('projection removes almost all divergence', () => {
  const f = new Fluid(32, { iterations: 300 });
  randomVelocity(f);
  const before = f.divergence();
  f.project(f.u, f.v);
  const after = f.divergence();
  assert.ok(after < before * 0.1, `divergence ${before} -> ${after}`);
});

test('projection keeps a divergence-free field unchanged', () => {
  const f = new Fluid(32, { iterations: 40 });
  const N = f.N;
  // A rigid rotation u = -(y - c), v = (x - c) has zero divergence.
  for (let j = 0; j <= N + 1; j++) for (let i = 0; i <= N + 1; i++) { f.u[f.IX(i, j)] = -(j - N / 2) / N; f.v[f.IX(i, j)] = (i - N / 2) / N; }
  const k = f.IX(N / 2 + 3, N / 2 - 4), u0 = f.u[k], v0 = f.v[k];
  f.project(f.u, f.v);
  assert.ok(Math.abs(f.u[k] - u0) < 0.02 && Math.abs(f.v[k] - v0) < 0.02);
});

test('advection moves dye downstream with the flow', () => {
  const f = new Fluid(64);
  f.u.fill(0.5); // flow to the right
  const c = f.IX(20, 32);
  f.dens[0][c] = 100;
  const tmp = new Float32Array(f.size);
  tmp.set(f.dens[0]);
  f.advect(0, f.dens[0], tmp, f.u, f.v, 0.1); // moves 0.1 * 64 * 0.5 = 3.2 cells
  let mx = 0, sum = 0;
  for (let i = 1; i <= f.N; i++) { const val = f.dens[0][f.IX(i, 32)]; mx += i * val; sum += val; }
  assert.ok(Math.abs(mx / sum - 23.2) < 0.6, `centre of dye at ${mx / sum}`);
});

test('diffusion in a closed box spreads dye but conserves it', () => {
  const f = new Fluid(32, { iterations: 40 });
  f.dens[1][f.IX(16, 16)] = 50;
  const x0 = new Float32Array(f.size); x0.set(f.dens[1]);
  f.diffuse(0, f.dens[1], x0, 0.001, 0.1);
  let sum = 0; for (let j = 1; j <= f.N; j++) for (let i = 1; i <= f.N; i++) sum += f.dens[1][f.IX(i, j)];
  assert.ok(Math.abs(sum - 50) < 0.5, `sum ${sum}`);
  assert.ok(f.dens[1][f.IX(16, 16)] < 50 && f.dens[1][f.IX(17, 16)] > 0);
});

test('a centred upward jet stays centred and moves up', () => {
  const f = new Fluid(40, { iterations: 30 });
  for (let s = 0; s < 10; s++) { f.splat(20.5, 32, 0, -2, [1, 1, 1], 4); f.step(0.1); }
  let cx = 0, cy = 0, m = 0;
  for (let j = 1; j <= 40; j++) for (let i = 1; i <= 40; i++) { const d = f.dens[0][f.IX(i, j)]; cx += i * d; cy += j * d; m += d; }
  assert.ok(Math.abs(cx / m - 20.5) < 0.5, `centre x ${cx / m}`);
  assert.ok(cy / m < 32, `centre y ${cy / m}`);
});

test('no flow enters solid obstacles and the field stays finite', () => {
  const f = new Fluid(48, { inflow: 1, vorticity: 3, iterations: 20 });
  f.addSolidCircle(14, 24, 4);
  for (let s = 0; s < 60; s++) { f.splat(3, 24, 0, 0, [1, 0, 0], 3); f.step(0.05); }
  let inside = 0, finite = true;
  for (let k = 0; k < f.size; k++) { if (!Number.isFinite(f.u[k]) || !Number.isFinite(f.v[k])) finite = false; if (f.solid[k]) inside += Math.abs(f.u[k]) + Math.abs(f.v[k]) + f.dens[0][k]; }
  assert.ok(finite);
  assert.equal(inside, 0);
  // Dye has travelled past the obstacle.
  let downstream = 0; for (let j = 1; j <= 48; j++) downstream += f.dens[0][f.IX(30, j)];
  assert.ok(downstream > 0.1, `downstream dye ${downstream}`);
});

test('buoyant smoke rises', () => {
  const f = new Fluid(48, { buoyancy: 4, iterations: 20 });
  for (let s = 0; s < 40; s++) { f.splat(24, 44, 0, 0, [1, 1, 1], 3); f.step(0.05); }
  let cy = 0, m = 0;
  for (let j = 1; j <= 48; j++) for (let i = 1; i <= 48; i++) { const d = f.dens[0][f.IX(i, j)]; cy += j * d; m += d; }
  assert.ok(cy / m < 40, `centre of smoke at row ${cy / m}`);
});
