# DiffEqPE — The "Pro Enough" Guide to Differential Equations

A friendly, practical first course in differential equations for students and young engineers: set problems up, solve the standard cases by hand, check them with Python, and know when an answer is nonsense. Assumes The "Pro Enough" Guide to Calculus.

## Files in This Repository

- **[`pro-enough-differential-equations-guide.md`](pro-enough-differential-equations-guide.md)** — Full Markdown source (math, Mermaid diagrams, code, exercises).
- **[`pro-enough-differential-equations-guide.html`](pro-enough-differential-equations-guide.html)** — Standalone, offline, print-ready HTML.
- **[`pro-enough-differential-equations-guide.pdf`](pro-enough-differential-equations-guide.pdf)** — Ready-to-share PDF.
- **[`figures/`](figures/)** — SVG figures and `make_figures.py`, the script that regenerates them.

## What's Inside

1. **Part 1: Speaking the Language** — Why nature speaks in rates (90-second history), order and linearity, initial value problems and existence/uniqueness in plain words, slope fields, and a Python lab with NumPy, SciPy, SymPy and Matplotlib.
2. **Part 2: First-Order Equations** — Separable equations, the integrating factor, growth and decay, Newton cooling (with curve fitting), mixing tanks, logistic growth, phase lines and harvesting.
3. **Part 3: Solving Anything Numerically** — Euler, improved Euler and RK4, step size and stability, `solve_ivp` with events, and stiff problems.
4. **Part 4: Oscillators, Laplace and Systems** — Mass-spring-damper, the characteristic equation, the three damping cases, resonance, undetermined coefficients and variation of parameters, Laplace transforms, transfer functions, eigenvalues and the phase plane.
5. **Part 5: Running Scenario — Tune a Car Suspension** — A quarter-car model from free-body diagrams, hand solutions and mode shapes, step bumps via Laplace, wavy roads and transmissibility, full simulation, the comfort-versus-grip trade-off, and a nonlinear bump stop.
6. **Part 6: Nonlinear Worlds, PDEs and Control** — Linearization and the pendulum, Lotka–Volterra and SIR, Lorenz chaos, heat and wave equations, finite differences, PID control, and a "My answer is wrong, now what?" playbook.
7. **Appendix A:** Cheat sheet (formulas, Laplace table, numerical methods, Python one-liners, Greek letters).
8. **Appendix B:** A–Z glossary.
9. **Appendix C:** Where to learn more.
10. **Appendix D:** Answers to every Try It Yourself problem.

## Build

```bash
~/Claude/pe-guides-kit/.venv/bin/python ~/Claude/pe-guides-kit/build_guide.py ~/Claude/DiffEqPE/pro-enough-differential-equations-guide.md
```

Regenerate the figures with:

```bash
uv run --no-project --with numpy --with matplotlib --with scipy --with sympy python figures/make_figures.py
```

## Read It Online

The latest edition of this guide, and the rest of the series, is free at **[proenough.com/guides](https://proenough.com/guides/)**.

## Suggest a Change

Corrections and improvements are welcome. [Open an issue](../../issues/new/choose) to flag a mistake, or send a pull request that edits `pro-enough-differential-equations-guide.md` (the HTML and PDF are rebuilt after merging). See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the details.

## License

© 2026 Sam Posten, ProEnough LLC. Licensed under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) (see [`LICENSE`](LICENSE)). You're free to read, print, share, and adapt it, including for classes and workshops, as long as you credit "Sam Posten, ProEnough LLC (proenough.com)" and share adapted versions under the same license.
