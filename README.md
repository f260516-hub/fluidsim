# Fluidsim

**A real-time fluid simulation in the browser.** Drag to stir coloured ink, watch buoyant smoke rise, or blow wind past an obstacle you draw yourself. It solves the incompressible Navier-Stokes equations on a grid, live, at 60 frames per second on a laptop.

**Open it:** https://f260516-hub.github.io/fluidsim/

| Wind tunnel | Rising smoke |
|---|---|
| ![Wind tunnel](docs/tunnel.png) | ![Smoke](docs/smoke.png) |

*(rendered with `tools/snapshot.js`, which runs the same solver without a browser)*

## How it works

The solver follows Jos Stam's **Stable Fluids** (SIGGRAPH 1999), the method used in many games and visual effects, with extensions:

1. **Forces:** user strokes, emitters and **buoyancy** (warm smoke rises; temperature is advected with the flow and cools over time)
2. **Vorticity confinement** (Fedkiw, Stam & Jensen 2001): measures the curl of the velocity field and pushes small swirls back in, which numerical dissipation would otherwise smear away
3. **Diffusion** (viscosity) solved implicitly with Gauss-Seidel relaxation, so it is stable for any time step
4. **Projection:** solves a Poisson equation for pressure and subtracts its gradient, making the flow **divergence free** (incompressible)
5. **Semi-Lagrangian advection:** each cell traces backwards along the velocity and samples where its contents came from, unconditionally stable
6. Projection again, then the dye (three colour channels) is diffused and advected

**Boundaries:** walls reflect the normal velocity; obstacles you draw are solid cells with no-slip velocity, zero dye and a zero-gradient pressure condition; the wind tunnel has an inflow edge on the left and an open outflow edge on the right.

## Tests

`npm test` runs 7 tests on the solver:

- **projection cuts the divergence of a random smooth field by more than 90%**, and leaves an already divergence-free rotation unchanged
- advection carries dye downstream by exactly the expected distance
- diffusion in a closed box spreads dye while conserving its total
- a centred jet stays centred and rises
- with inflow, an obstacle and vorticity confinement, no velocity or dye ever enters the solid, the field stays finite, and dye flows past the obstacle
- buoyant smoke rises

## Run locally

```bash
python3 -m http.server 8000           # open http://localhost:8000
npm test
node tools/snapshot.js tunnel 900     # render a scene to docs/tunnel.png
```

## Built with AI

This project was built openly with AI.

- **Aoun** chose the project, set the goals (a real physics solver, interactive in a browser link, tested against the physics) and directs the work.
- **Claude** (Anthropic's AI assistant) wrote the solver, the app, the tests and this README.
- Tests run on every push with GitHub Actions.

## License

MIT
