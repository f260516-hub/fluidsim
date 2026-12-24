// Incompressible fluid solver after Jos Stam, "Stable Fluids" (SIGGRAPH 1999) and
// "Real-Time Fluid Dynamics for Games" (2003), extended with solid obstacles,
// vorticity confinement (Fedkiw et al. 2001), buoyancy and an inflow boundary for wind-tunnel scenes.
//
// The grid has (N+2) x (N+2) cells; the outer ring holds boundary values.

export class Fluid {
  constructor(N = 128, { viscosity = 0, diffusion = 0, iterations = 20, vorticity = 0, buoyancy = 0, inflow = 0 } = {}) {
    this.N = N;
    this.size = (N + 2) * (N + 2);
    Object.assign(this, { viscosity, diffusion, iterations, vorticity, buoyancy, inflow });
    const f = () => new Float32Array(this.size);
    this.u = f(); this.v = f(); this.u0 = f(); this.v0 = f();
    this.dens = [f(), f(), f()]; this.dens0 = [f(), f(), f()]; // RGB dye
    this.temp = f(); this.temp0 = f();
    this.solid = new Uint8Array(this.size);
    this.curl = f(); this.p = f(); this.div = f();
  }

  IX(i, j) { return i + (this.N + 2) * j; }

  // Boundary conditions: b = 1 for horizontal velocity, 2 for vertical, 0 for dye, -1 for pressure.
  // Walls reflect the normal velocity; solid cells copy (and negate) from their fluid neighbours.
  setBnd(b, x) {
    const N = this.N, IX = (i, j) => i + (N + 2) * j;
    for (let i = 1; i <= N; i++) {
      x[IX(0, i)] = b === 1 ? (this.inflow ? this.inflow : -x[IX(1, i)]) : x[IX(1, i)];
      x[IX(N + 1, i)] = b === 1 && !this.inflow ? -x[IX(N, i)] : x[IX(N, i)];
      x[IX(i, 0)] = b === 2 ? -x[IX(i, 1)] : x[IX(i, 1)];
      x[IX(i, N + 1)] = b === 2 ? -x[IX(i, N)] : x[IX(i, N)];
    }
    if (this.inflow && b === 0) for (let i = 1; i <= N; i++) x[IX(0, i)] = 0;
    x[IX(0, 0)] = 0.5 * (x[IX(1, 0)] + x[IX(0, 1)]);
    x[IX(0, N + 1)] = 0.5 * (x[IX(1, N + 1)] + x[IX(0, N)]);
    x[IX(N + 1, 0)] = 0.5 * (x[IX(N, 0)] + x[IX(N + 1, 1)]);
    x[IX(N + 1, N + 1)] = 0.5 * (x[IX(N, N + 1)] + x[IX(N + 1, N)]);
    if (this.hasSolids) {
      for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
        const k = IX(i, j);
        if (!this.solid[k]) continue;
        if (b === 0) x[k] = 0; // no dye inside solids
        else if (b === -1) {
          // pressure: average of fluid neighbours, so there is no pressure gradient into the wall
          let s = 0, n = 0;
          for (const o of [k - 1, k + 1, k - (N + 2), k + (N + 2)]) if (!this.solid[o]) { s += x[o]; n++; }
          x[k] = n ? s / n : 0;
        } else x[k] = 0; // no-slip: velocity is zero inside solids
      }
    }
  }

  // Solve (1 + 4a) x - a * sum(neighbours) = x0 by Gauss-Seidel relaxation.
  linSolve(b, x, x0, a, c) {
    const N = this.N, W = N + 2, inv = 1 / c;
    for (let it = 0; it < this.iterations; it++) {
      for (let j = 1; j <= N; j++) {
        let k = 1 + W * j;
        for (let i = 1; i <= N; i++, k++) x[k] = (x0[k] + a * (x[k - 1] + x[k + 1] + x[k - W] + x[k + W])) * inv;
      }
      this.setBnd(b, x);
    }
  }

  diffuse(b, x, x0, rate, dt) {
    const a = dt * rate * this.N * this.N;
    if (a === 0) { x.set(x0); this.setBnd(b, x); return; }
    this.linSolve(b, x, x0, a, 1 + 4 * a);
  }

  // Semi-Lagrangian advection: trace each cell centre backwards through the velocity field.
  advect(b, d, d0, u, v, dt) {
    const N = this.N, W = N + 2, dt0 = dt * N;
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
      const k = i + W * j;
      if (this.solid[k]) { d[k] = 0; continue; }
      let x = i - dt0 * u[k], y = j - dt0 * v[k];
      x = Math.min(N + 0.5, Math.max(0.5, x)); y = Math.min(N + 0.5, Math.max(0.5, y));
      const i0 = Math.floor(x), j0 = Math.floor(y), s1 = x - i0, t1 = y - j0, s0 = 1 - s1, t0 = 1 - t1;
      d[k] = s0 * (t0 * d0[i0 + W * j0] + t1 * d0[i0 + W * (j0 + 1)]) + s1 * (t0 * d0[i0 + 1 + W * j0] + t1 * d0[i0 + 1 + W * (j0 + 1)]);
    }
    this.setBnd(b, d);
  }

  // Helmholtz-Hodge projection: subtract the pressure gradient so the velocity field is divergence free.
  project(u, v) {
    const N = this.N, W = N + 2, h = 1 / N, p = this.p, div = this.div;
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
      const k = i + W * j;
      div[k] = -0.5 * h * (u[k + 1] - u[k - 1] + v[k + W] - v[k - W]);
      p[k] = 0;
    }
    this.setBnd(-1, div); this.setBnd(-1, p);
    this.linSolve(-1, p, div, 1, 4);
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
      const k = i + W * j;
      u[k] -= 0.5 * (p[k + 1] - p[k - 1]) / h;
      v[k] -= 0.5 * (p[k + W] - p[k - W]) / h;
    }
    this.setBnd(1, u); this.setBnd(2, v);
  }

  divergence() {
    const N = this.N, W = N + 2;
    let s = 0;
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
      const k = i + W * j;
      if (this.solid[k]) continue;
      s += Math.abs(0.5 * N * (this.u[k + 1] - this.u[k - 1] + this.v[k + W] - this.v[k - W]));
    }
    return s / (N * N);
  }

  // Vorticity confinement puts back the small swirls that numerical dissipation smears out.
  confine(dt) {
    if (!this.vorticity) return;
    const N = this.N, W = N + 2, u = this.u, v = this.v, w = this.curl;
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) {
      const k = i + W * j;
      w[k] = 0.5 * N * ((v[k + 1] - v[k - 1]) - (u[k + W] - u[k - W]));
    }
    for (let j = 2; j < N; j++) for (let i = 2; i < N; i++) {
      const k = i + W * j;
      let nx = 0.5 * N * (Math.abs(w[k + 1]) - Math.abs(w[k - 1])), ny = 0.5 * N * (Math.abs(w[k + W]) - Math.abs(w[k - W]));
      const len = Math.hypot(nx, ny) + 1e-5;
      nx /= len; ny /= len;
      u[k] += dt * this.vorticity * ny * w[k] / N;
      v[k] -= dt * this.vorticity * nx * w[k] / N;
    }
  }

  addSolidCircle(cx, cy, r) {
    const N = this.N;
    for (let j = 1; j <= N; j++) for (let i = 1; i <= N; i++) if ((i - cx) ** 2 + (j - cy) ** 2 <= r * r) this.solid[this.IX(i, j)] = 1;
    this.hasSolids = true;
  }

  // Add velocity and dye at a grid point (used for mouse/touch input and emitters).
  splat(x, y, dx, dy, color, radius = 4) {
    const N = this.N;
    for (let j = Math.max(1, Math.floor(y - radius)); j <= Math.min(N, Math.ceil(y + radius)); j++)
      for (let i = Math.max(1, Math.floor(x - radius)); i <= Math.min(N, Math.ceil(x + radius)); i++) {
        const d2 = (i - x) ** 2 + (j - y) ** 2;
        if (d2 > radius * radius) continue;
        const k = this.IX(i, j), w = Math.exp(-d2 / (radius * radius * 0.5));
        if (this.solid[k]) continue;
        this.u[k] += dx * w; this.v[k] += dy * w;
        if (color) for (let c = 0; c < 3; c++) this.dens[c][k] += color[c] * w;
        this.temp[k] = Math.max(this.temp[k], w); // temperature saturates instead of piling up
      }
  }

  step(dt = 0.1) {
    const { u, v, u0, v0 } = this;
    // Buoyancy: warm dye rises (negative y is up on screen).
    if (this.buoyancy) for (let k = 0; k < this.size; k++) v[k] -= dt * this.buoyancy * this.temp[k];
    this.confine(dt);
    if (this.hasSolids) for (let k = 0; k < this.size; k++) if (this.solid[k]) { u[k] = 0; v[k] = 0; }
    u0.set(u); v0.set(v);
    this.diffuse(1, u, u0, this.viscosity, dt); this.diffuse(2, v, v0, this.viscosity, dt);
    this.project(u, v);
    u0.set(u); v0.set(v);
    this.advect(1, u, u0, u0, v0, dt); this.advect(2, v, v0, u0, v0, dt);
    this.project(u, v);
    for (let c = 0; c < 3; c++) {
      this.dens0[c].set(this.dens[c]);
      this.diffuse(0, this.dens[c], this.dens0[c], this.diffusion, dt);
      this.dens0[c].set(this.dens[c]);
      this.advect(0, this.dens[c], this.dens0[c], u, v, dt);
    }
    this.temp0.set(this.temp);
    this.advect(0, this.temp, this.temp0, u, v, dt);
    for (let k = 0; k < this.size; k++) { this.temp[k] *= 0.99; for (let c = 0; c < 3; c++) this.dens[c][k] *= 0.998; }
  }

  totalDye() { let s = 0; for (const d of this.dens) for (let k = 0; k < this.size; k++) s += d[k]; return s; }
}
