#!/usr/bin/env python3
"""Rebuild every SVG figure in The "Pro Enough" Guide to Differential Equations.

Run from the repo root:
    uv run --no-project --with numpy --with matplotlib --with scipy --with sympy \
        python figures/make_figures.py
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle
from scipy.integrate import solve_ivp

OUT = Path(__file__).resolve().parent
BLUE, RED, GREEN, INK = "#2563eb", "#dc2626", "#16a34a", "#0f172a"
GRAY, AMBER = "#94a3b8", "#d97706"

plt.rcParams.update({
    "svg.fonttype": "none",
    "font.size": 10.5,
    "axes.labelsize": 11,
    "axes.edgecolor": INK,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "lines.linewidth": 2,
})

# Quarter-car baseline used throughout Part 5
MS, MU, KS, KT, CS = 300.0, 40.0, 20_000.0, 200_000.0, 1_500.0


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / f"{name}.svg", format="svg")
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------- 1. slope field
def slope_field():
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    t, y = np.meshgrid(np.linspace(0, 4, 21), np.linspace(-2, 3, 21))
    s = t - y
    n = np.sqrt(1 + s**2)
    ax.quiver(t, y, 1 / n, s / n, angles="xy", color=GRAY, pivot="mid",
              scale=28, width=0.003, headwidth=0, headlength=0, headaxislength=0)
    tt = np.linspace(0, 4, 200)
    for C, col in [(-2, BLUE), (0, BLUE), (1, GREEN), (3, BLUE), (4, BLUE)]:
        ax.plot(tt, tt - 1 + C * np.exp(-tt), color=col if C != 1 else GREEN)
    ax.plot(tt, tt - 1, "--", color=RED, lw=1.6, label="y = t - 1 (all solutions approach it)")
    ax.plot([0], [0], "o", color=GREEN, ms=6)
    ax.annotate("y(0) = 0", (0, 0), (0.35, -1.3), color=GREEN,
                arrowprops=dict(arrowstyle="->", color=GREEN))
    ax.set_xlim(0, 4); ax.set_ylim(-2, 3)
    ax.set_xlabel("t"); ax.set_ylabel("y")
    ax.legend(loc="upper left")
    save(fig, "fig01_slope_field")


# ---------------------------------------------------------------- 2. logistic
def logistic():
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.4), gridspec_kw={"width_ratios": [3, 1]})
    K, r = 1000, 0.5
    t = np.linspace(0, 16, 300)
    for P0 in [50, 100, 300, 1500, 1800]:
        P = K / (1 + (K - P0) / P0 * np.exp(-r * t))
        ax.plot(t, P, color=BLUE if P0 < K else AMBER)
    ax.axhline(K, ls="--", color=GREEN, lw=1.4)
    ax.axhline(0, ls="--", color=RED, lw=1.4)
    ax.text(16, K + 40, "K = 1000 (stable)", ha="right", color=GREEN)
    ax.text(16, 40, "P = 0 (unstable)", ha="right", color=RED)
    ax.set_xlabel("t"); ax.set_ylabel("P(t)"); ax.set_ylim(-60, 1900)
    # phase line: dP/dt vs P
    P = np.linspace(-100, 1900, 300)
    ax2.plot(r * P * (1 - P / K), P, color=INK)
    ax2.axvline(0, color=GRAY, lw=1)
    ax2.plot([0, 0], [0, K], "o", color=INK, mfc="white")
    for y0, d in [(500, 1), (1500, -1)]:
        ax2.annotate("", (0, y0 + 120 * d), (0, y0 - 120 * d),
                     arrowprops=dict(arrowstyle="->", color=INK, lw=2))
    ax2.set_xlabel("dP/dt"); ax2.set_ylim(-60, 1900); ax2.set_yticklabels([])
    save(fig, "fig02_logistic")


# ---------------------------------------------------------------- 3. numerics
def numerics():
    def euler(f, y0, T, h):
        y = y0
        for k in range(round(T / h)):
            y = y + h * f(k * h, y)
        return y

    def heun(f, y0, T, h):
        y = y0
        for k in range(round(T / h)):
            t = k * h
            k1 = f(t, y); k2 = f(t + h, y + h * k1)
            y = y + h / 2 * (k1 + k2)
        return y

    def rk4(f, y0, T, h):
        y = y0
        for k in range(round(T / h)):
            t = k * h
            k1 = f(t, y); k2 = f(t + h / 2, y + h / 2 * k1)
            k3 = f(t + h / 2, y + h / 2 * k2); k4 = f(t + h, y + h * k3)
            y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        return y

    f = lambda t, y: y
    hs = 1 / np.array([4, 8, 16, 32, 64, 128, 256])
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    for meth, col, lab in [(euler, RED, "Euler (slope 1)"), (heun, AMBER, "Improved Euler (slope 2)"),
                           (rk4, BLUE, "RK4 (slope 4)")]:
        err = [abs(meth(f, 1.0, 1.0, h) - np.e) for h in hs]
        ax.loglog(hs, err, "o-", color=col, label=lab, ms=4)
    ax.set_xlabel("step size h"); ax.set_ylabel("error at t = 1")
    ax.set_ylim(3e-13, 1.5)
    ax.legend(fontsize=8.0, loc="lower right", handlelength=1.4, frameon=True,
              facecolor="white", framealpha=0.92, edgecolor="none")
    # stability: y' = -20 y
    lam = 20
    for h, col, lab in [(0.04, GREEN, "h = 0.04 (stable)"), (0.11, RED, "h = 0.11 (unstable)")]:
        n = int(1.0 / h) + 1
        ts = np.arange(n) * h
        ax2.plot(ts, (1 - h * lam) ** np.arange(n), "o-", color=col, ms=3, lw=1.4, label=lab)
    tt = np.linspace(0, 1, 200)
    ax2.plot(tt, np.exp(-lam * tt), color=INK, lw=1.2, label="exact")
    ax2.set_ylim(-3, 3); ax2.set_xlabel("t"); ax2.set_ylabel("y")
    ax2.legend(fontsize=8.2, loc="lower left", frameon=True,
               facecolor="white", framealpha=0.92, edgecolor="none")
    save(fig, "fig03_numerics")


# ---------------------------------------------------------------- 4. damping cases
def damping_cases():
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    t = np.linspace(0, 8, 600)
    wn = 2.0
    for z, col, lab in [(0.15, BLUE, "underdamped, zeta = 0.15"), (1.0, GREEN, "critically damped, zeta = 1"),
                        (2.5, RED, "overdamped, zeta = 2.5")]:
        sol = solve_ivp(lambda t, x: [x[1], -2 * z * wn * x[1] - wn**2 * x[0]], (0, 8), [1, 0],
                        t_eval=t, rtol=1e-9, atol=1e-12)
        ax.plot(t, sol.y[0], color=col, label=lab)
    ax.plot(t, np.exp(-0.15 * wn * t), ":", color=BLUE, lw=1.2)
    ax.plot(t, -np.exp(-0.15 * wn * t), ":", color=BLUE, lw=1.2)
    ax.axhline(0, color=GRAY, lw=0.8)
    ax.set_xlabel("t (s)"); ax.set_ylabel("x(t)"); ax.legend(loc="upper right")
    save(fig, "fig04_damping_cases")


# ---------------------------------------------------------------- 5. resonance
def resonance():
    fig, ax = plt.subplots(figsize=(6.5, 3.3))
    r = np.linspace(0, 3, 600)
    for z, col in [(0.05, RED), (0.15, AMBER), (0.3, BLUE), (0.7, GREEN), (1.0, INK)]:
        ax.plot(r, 1 / np.sqrt((1 - r**2) ** 2 + (2 * z * r) ** 2), color=col, label=f"zeta = {z}")
    ax.set_ylim(0, 6); ax.set_xlim(0, 3)
    ax.set_xlabel("frequency ratio  omega / omega_n"); ax.set_ylabel("amplitude ratio  X k / F0")
    ax.legend(loc="upper right")
    save(fig, "fig05_resonance")


# ---------------------------------------------------------------- 6. phase portraits
def phase_portraits():
    cases = [("Stable node", [[-2, 0], [0, -1]]), ("Saddle", [[1, 1], [4, 1]]),
             ("Stable spiral", [[-0.5, 2], [-2, -0.5]]), ("Center", [[0, 1], [-4, 0]])]
    fig, axs = plt.subplots(2, 2, figsize=(6.5, 5.6))
    X, Y = np.meshgrid(np.linspace(-2, 2, 30), np.linspace(-2, 2, 30))
    for ax, (name, A) in zip(axs.flat, cases):
        A = np.array(A, float)
        U = A[0, 0] * X + A[0, 1] * Y
        V = A[1, 0] * X + A[1, 1] * Y
        ax.streamplot(X, Y, U, V, color=BLUE, density=0.9, linewidth=1, arrowsize=0.9)
        ax.plot(0, 0, "o", color=RED, ms=5)
        tr, det = np.trace(A), np.linalg.det(A)
        ax.set_title(f"{name}  (tr = {tr:g}, det = {det:g})", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
        for s in ax.spines.values():
            s.set_visible(True); s.set_color(GRAY)
    save(fig, "fig06_phase_portraits")


# ---------------------------------------------------------------- 7. quarter car sketch
def spring(ax, x, y0, y1, w=0.12, n=6, color=INK):
    ys = np.linspace(y0, y1, 2 * n + 3)
    xs = np.full_like(ys, x)
    xs[2:-2] = x + w * np.array([(-1) ** k for k in range(2 * n - 1)])
    ax.plot(xs, ys, color=color, lw=1.8)


def damper(ax, x, y0, y1, w=0.1, color=INK):
    m = (y0 + y1) / 2
    ax.plot([x, x], [y0, m - 0.05], color=color, lw=1.8)
    ax.plot([x - w, x - w, x + w, x + w], [m + 0.12, m - 0.12, m - 0.12, m + 0.12], color=color, lw=1.8)
    ax.plot([x - w * 0.7, x + w * 0.7], [m + 0.02, m + 0.02], color=color, lw=2.5)
    ax.plot([x, x], [m + 0.02, y1], color=color, lw=1.8)


def quarter_car():
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.set_xlim(-1.6, 3.0); ax.set_ylim(-0.25, 3.0); ax.axis("off")
    xr = np.linspace(-1.2, 1.4, 200)
    ax.plot(xr, 0.05 * np.sin(6 * xr) + 0.0, color=INK, lw=1.5)
    ax.fill_between(xr, -0.25, 0.05 * np.sin(6 * xr), color="#e2e8f0")
    # tire spring
    spring(ax, 0.1, 0.05, 0.75, color=INK)
    ax.text(0.32, 0.38, "k_t (tire)", va="center")
    ax.add_patch(Rectangle((-0.45, 0.75), 1.1, 0.45, fc="#dbeafe", ec=BLUE, lw=2))
    ax.text(0.1, 0.975, "m_u (wheel, hub, brake)", ha="center", va="center", fontsize=9.5)
    # suspension
    spring(ax, -0.15, 1.2, 2.0)
    damper(ax, 0.35, 1.2, 2.0)
    ax.text(-0.4, 1.6, "k_s", ha="right", va="center")
    ax.text(0.55, 1.6, "c_s", ha="left", va="center")
    ax.add_patch(Rectangle((-0.75, 2.0), 1.7, 0.55, fc="#fee2e2", ec=RED, lw=2))
    ax.text(0.1, 2.275, "m_s (quarter of the body)", ha="center", va="center", fontsize=9.5)
    # coordinate arrows
    for yb, lab in [(2.275, "x_s"), (0.975, "x_u")]:
        ax.annotate("", (1.25, yb + 0.25), (1.25, yb - 0.1), arrowprops=dict(arrowstyle="->", color=INK))
        ax.text(1.32, yb + 0.05, lab, va="center")
    ax.annotate("", (1.6, 0.3), (1.6, -0.05), arrowprops=dict(arrowstyle="->", color=INK))
    ax.text(1.67, 0.1, "y (road)", va="center")
    ax.text(1.95, 2.55, "Up is positive.\nEach x is measured from\nits static equilibrium.", fontsize=9.5,
            va="top")
    save(fig, "fig07_quarter_car")


def qc_matrices(cs=CS, ks=KS, kt=KT, ms=MS, mu=MU):
    A = np.array([[0, 1, 0, 0],
                  [-ks / ms, -cs / ms, ks / ms, cs / ms],
                  [0, 0, 0, 1],
                  [ks / mu, cs / mu, -(ks + kt) / mu, -cs / mu]])
    B = np.array([0, 0, 0, kt / mu])
    return A, B


# ---------------------------------------------------------------- 8. quarter-car step / bounce
def qc_responses():
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    t = np.linspace(0, 3, 800)
    wn = np.sqrt(KS / MS); z = CS / (2 * np.sqrt(KS * MS)); wd = wn * np.sqrt(1 - z**2)
    x = 0.05 * np.exp(-z * wn * t) * (np.cos(wd * t) + z * wn / wd * np.sin(wd * t))
    ax.plot(t, 100 * x, color=BLUE)
    ax.axhline(0, color=GRAY, lw=0.8)
    ax.set_xlabel("t (s)"); ax.set_ylabel("body position (cm)")
    ax.set_title("Bounce test, 1-DOF by hand", fontsize=10)
    for cs, col in [(600, RED), (1500, BLUE), (3500, GREEN)]:
        A, B = qc_matrices(cs)
        sol = solve_ivp(lambda tt, s: A @ s + B * (0.05 if tt >= 0.2 else 0.0), (0, 3), np.zeros(4),
                        t_eval=t, max_step=0.002)
        ax2.plot(t, 100 * sol.y[0], color=col, label=f"c_s = {cs}")
    ax2.plot(t, np.where(t >= 0.2, 5, 0), ":", color=INK, lw=1.2, label="road")
    ax2.set_xlabel("t (s)"); ax2.set_ylabel("body position (cm)")
    ax2.set_title("5 cm step, full quarter car", fontsize=10)
    ax2.legend(fontsize=8.5, loc="lower right")
    save(fig, "fig08_qc_responses")


# ---------------------------------------------------------------- 9. frequency response
def qc_frequency():
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    wn = np.sqrt(KS / MS)
    r = np.linspace(0.01, 3, 600)
    for cs, col in [(600, RED), (1500, BLUE), (3500, GREEN)]:
        z = cs / (2 * np.sqrt(KS * MS))
        T = np.sqrt((1 + (2 * z * r) ** 2) / ((1 - r**2) ** 2 + (2 * z * r) ** 2))
        ax.plot(r, T, color=col, label=f"zeta = {z:.2f}")
    ax.axvline(np.sqrt(2), color=GRAY, ls="--", lw=1)
    ax.text(np.sqrt(2) + 0.05, 3.6, "sqrt(2)", color=INK, fontsize=9)
    ax.set_ylim(0, 4.2); ax.set_xlabel("omega / omega_n"); ax.set_ylabel("|X / Y|")
    ax.set_title("1-DOF transmissibility", fontsize=10); ax.legend(fontsize=8.5)
    f = np.logspace(-1, np.log10(30), 600)
    for cs, col in [(600, RED), (1500, BLUE), (3500, GREEN)]:
        A, B = qc_matrices(cs)
        H = [np.linalg.solve(2j * np.pi * fi * np.eye(4) - A, B)[0] for fi in f]
        ax2.loglog(f, np.abs(H), color=col)
    ax2.set_xlabel("road frequency (Hz)"); ax2.set_ylabel("|X_s / Y|")
    ax2.set_title("Quarter car: two peaks", fontsize=10)
    ax2.set_ylim(1e-3, 30)
    ax2.text(1.25, 8, "body ~1.2 Hz", ha="center", fontsize=9)
    ax2.text(11.8, 0.3, "wheel hop\n~12 Hz", ha="center", fontsize=9)
    save(fig, "fig09_qc_frequency")


# ---------------------------------------------------------------- 10. trade-off
def qc_metrics(cs, ks=KS):
    f = np.linspace(0.1, 30, 6000)
    A, B = qc_matrices(cs, ks)
    w = 2 * np.pi * f
    acc, tire = [], []
    for wi in w:
        x = np.linalg.solve(1j * wi * np.eye(4) - A, B)
        acc.append(A[1] @ x)
        tire.append(x[2] - 1.0)
    road = 1 / (1j * w)  # white-noise road velocity -> displacement
    a = np.sqrt(np.trapezoid(np.abs(np.array(acc) * road) ** 2, f))
    d = np.sqrt(np.trapezoid(np.abs(np.array(tire) * road) ** 2, f))
    return a, KT * d


def tradeoff():
    a0, d0 = qc_metrics(CS)
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    cvals = [400, 600, 800, 1000, 1500, 2000, 2500, 3000, 4000, 5000]
    offsets = {400: (6, 2), 1000: (6, 4), 1500: (8, 5), 2500: (-12, -13), 5000: (-28, 7)}
    for ks, col in [(14_000, GREEN), (20_000, BLUE), (30_000, RED)]:
        pts = np.array([qc_metrics(c, ks) for c in cvals])
        ax.plot(100 * pts[:, 0] / a0, 100 * pts[:, 1] / d0, "o-", color=col, ms=4, lw=1.6,
                label=f"k_s = {ks:,} N/m")
        if ks == 20_000:
            for c, (x, y) in zip(cvals, pts):
                if c in offsets:
                    ax.annotate(f"c_s={c}", (100 * x / a0, 100 * y / d0), offsets[c], textcoords="offset points",
                                fontsize=8)
    ax.plot(100, 100, "*", color=INK, ms=14)
    ax.set_xlim(72, 172); ax.set_ylim(86, 182)
    ax.set_xlabel("body acceleration, % of baseline  (lower = comfier)")
    ax.set_ylabel("tire load variation, % of baseline\n(lower = more grip)")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.56))
    save(fig, "fig10_tradeoff")


# ---------------------------------------------------------------- 11. bump stop
def bumpstop():
    gap, kb = 0.05, 150_000.0
    L, v = 3.7, 10.0
    T = L / v

    def rhs(t, s, H, use_stop):
        xs, vs, xu, vu = s
        y = H * np.sin(np.pi * t / T) ** 2 if 0 <= t <= T else 0.0
        z = xs - xu  # negative = compression
        fs = KS * z + CS * (vs - vu)
        if use_stop and z < -gap:
            fs -= kb * (-gap - z)  # stop pushes body up, wheel down
        return [vs, -fs / MS, vu, (fs - KT * (xu - y)) / MU]

    t = np.linspace(0, 2, 2000)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    for use, col, lab in [(False, BLUE, "linear"), (True, RED, "with bump stop")]:
        sol = solve_ivp(rhs, (0, 2), np.zeros(4), args=(0.13, use), t_eval=t, max_step=0.001)
        ax.plot(t, 100 * (sol.y[0] - sol.y[2]), color=col, label=lab)
    ax.axhline(-100 * gap, color=GRAY, ls="--", lw=1)
    ax.text(2, -100 * gap - 1.0, "stop engages", ha="right", fontsize=8.5)
    ax.set_xlabel("t (s)"); ax.set_ylabel("suspension travel (cm)")
    ax.set_title("13 cm hump at 36 km/h", fontsize=10)
    ax.legend(fontsize=8.5, loc="upper right")
    Hs = np.linspace(0.01, 0.14, 14)
    for use, col, lab in [(False, BLUE, "linear"), (True, RED, "with bump stop")]:
        peaks = []
        for H in Hs:
            sol = solve_ivp(rhs, (0, 2), np.zeros(4), args=(H, use), t_eval=t, max_step=0.001)
            acc = [rhs(tt, sol.y[:, k], H, use)[1] for k, tt in enumerate(t)]
            peaks.append(np.max(np.abs(acc)) / 9.81)
        ax2.plot(100 * Hs, peaks, "o-", color=col, ms=3.5, label=lab)
    ax2.set_xlabel("hump height (cm)"); ax2.set_ylabel("peak body acceleration (g)")
    ax2.set_title("Double the bump, double the jolt?", fontsize=10)
    ax2.legend(fontsize=8.5, loc="upper left")
    save(fig, "fig11_bumpstop")


# ---------------------------------------------------------------- 12. pendulum
def pendulum():
    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    th, w = np.meshgrid(np.linspace(-2 * np.pi, 2 * np.pi, 60), np.linspace(-3.5, 3.5, 40))
    ax.streamplot(th, w, w, -np.sin(th), color=GRAY, density=1.1, linewidth=0.8, arrowsize=0.8)
    E = 0.5 * w**2 + (1 - np.cos(th))
    ax.contour(th, w, E, levels=[2], colors=RED, linewidths=1.8)
    for x in [-2 * np.pi, 0, 2 * np.pi]:
        ax.plot(x, 0, "o", color=GREEN, ms=6)
    for x in [-np.pi, np.pi]:
        ax.plot(x, 0, "o", color=RED, ms=6)
    ax.set_xticks([-2 * np.pi, -np.pi, 0, np.pi, 2 * np.pi])
    ax.set_xticklabels(["-2pi", "-pi", "0", "pi", "2pi"])
    ax.set_xlabel("angle theta (rad)"); ax.set_ylabel("angular velocity")
    ax.text(0, 2.6, "spinning over the top", ha="center", fontsize=9, color=INK,
            bbox=dict(fc="white", ec="none", pad=1))
    ax.text(0, 0.55, "swinging", ha="center", fontsize=9, bbox=dict(fc="white", ec="none", pad=1))
    save(fig, "fig12_pendulum")


# ---------------------------------------------------------------- 13. LV and SIR
def populations():
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    a, b, c, d = 1.0, 0.1, 1.5, 0.075
    t = np.linspace(0, 20, 2000)
    sol = solve_ivp(lambda t, s: [a * s[0] - b * s[0] * s[1], -c * s[1] + d * s[0] * s[1]], (0, 20),
                    [10, 5], t_eval=t, rtol=1e-9, atol=1e-9)
    ax.plot(t, sol.y[0], color=BLUE, label="prey x")
    ax.plot(t, sol.y[1], color=RED, label="predators y")
    ax.set_ylim(0, 50)
    ax.set_xlabel("t"); ax.set_ylabel("population"); ax.legend(fontsize=8.5, loc="upper right", ncol=2)
    ax.set_title("Lotka-Volterra", fontsize=10)
    N, beta, gamma = 1000.0, 0.3, 0.1
    t = np.linspace(0, 160, 800)
    sol = solve_ivp(lambda t, s: [-beta * s[0] * s[1] / N, beta * s[0] * s[1] / N - gamma * s[1],
                                  gamma * s[1]], (0, 160), [999, 1, 0], t_eval=t)
    for k, col, lab in [(0, BLUE, "S"), (1, RED, "I"), (2, GREEN, "R")]:
        ax2.plot(t, sol.y[k], color=col, label=lab)
    ax2.set_xlabel("days"); ax2.set_ylabel("people"); ax2.legend(fontsize=8.5, loc="center right")
    ax2.set_title("SIR, R0 = 3", fontsize=10)
    save(fig, "fig13_populations")


# ---------------------------------------------------------------- 14. Lorenz
def lorenz():
    def f(t, s, sig=10.0, rho=28.0, beta=8 / 3):
        x, y, z = s
        return [sig * (y - x), x * (rho - z) - y, x * y - beta * z]

    t = np.linspace(0, 40, 20000)
    a = solve_ivp(f, (0, 40), [1, 1, 1], t_eval=t, rtol=1e-10, atol=1e-12)
    b = solve_ivp(f, (0, 40), [1 + 1e-8, 1, 1], t_eval=t, rtol=1e-10, atol=1e-12)
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(6.5, 3.3))
    ax.plot(a.y[0], a.y[2], color=BLUE, lw=0.4)
    ax.set_xlabel("x"); ax.set_ylabel("z"); ax.set_title("The butterfly (x vs z)", fontsize=10)
    ax2.plot(t, a.y[0], color=BLUE, lw=1.0, label="x(0) = 1")
    ax2.plot(t, b.y[0], color=RED, lw=1.0, ls="--", label="x(0) = 1 + 1e-8")
    ax2.set_xlim(0, 40); ax2.set_ylim(-20, 26); ax2.set_xlabel("t"); ax2.set_ylabel("x")
    ax2.legend(fontsize=8, loc="upper right", ncol=2); ax2.set_title("Same rules, tiny nudge", fontsize=10)
    save(fig, "fig14_lorenz")


# ---------------------------------------------------------------- 15. heat equation
def heat():
    L, alpha, N = 1.0, 0.01, 51
    x = np.linspace(0, L, N)
    dx = x[1] - x[0]
    dt = 0.4 * dx**2 / alpha
    u = np.sin(np.pi * x) + 0.5 * np.sin(3 * np.pi * x)
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    cols = [INK, BLUE, GREEN, AMBER, RED]
    marks = [0, 1, 3, 8, 20]
    t, k = 0.0, 0
    for target, col in zip(marks, cols):
        while t < target - 1e-12:
            u[1:-1] = u[1:-1] + alpha * dt / dx**2 * (u[2:] - 2 * u[1:-1] + u[:-2])
            t += dt
        exact = (np.exp(-alpha * np.pi**2 * t) * np.sin(np.pi * x)
                 + 0.5 * np.exp(-alpha * 9 * np.pi**2 * t) * np.sin(3 * np.pi * x))
        ax.plot(x, exact, color=col, lw=1.5, label=f"t = {target}")
        ax.plot(x[::5], u[::5], "o", color=col, ms=3.5)
    ax.set_xlabel("position x along the rod"); ax.set_ylabel("temperature u")
    ax.legend(loc="upper right", fontsize=9)
    save(fig, "fig15_heat")


if __name__ == "__main__":
    slope_field(); logistic(); numerics(); damping_cases(); resonance(); phase_portraits()
    quarter_car(); qc_responses(); qc_frequency(); tradeoff(); bumpstop(); pendulum()
    populations(); lorenz(); heat()
