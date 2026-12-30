# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Additional static illustrations and synchronized animations for WaterWaveBase tutorials."""
import math
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from style import docs, hs, plt, save, curve
from anim_helper import fig_to_rgb, save_gif

G = 9.80665
RHO_FRESH = 998.2
SIGMA_WATER = 0.0728


def solve_k(omega, d, g=G):
    """Exact linear gravity wavenumber k solving omega^2 = g k tanh(k d)."""
    k = max(omega * omega / g, omega / math.sqrt(g * d))
    for _ in range(30):
        kd = k * d
        th = math.tanh(kd)
        f = g * k * th - omega * omega
        df = g * (th + kd * (1.0 - th * th))
        dk = f / df
        k -= dk
        if abs(dk) <= 1e-14 * k:
            break
    return k


def phase_and_group(k, d, g=G):
    kd = k * d
    th = math.tanh(kd)
    c = math.sqrt(g * th / k)
    ratio = 0.5 * (1.0 + (2.0 * kd / math.sinh(2.0 * kd) if kd < 30.0 else 0.0))
    return c, c * ratio


def badge(ax, text, x=0.98, y=0.93, ha="right", color=hs.INK):
    return ax.text(
        x, y, text, transform=ax.transAxes, ha=ha, va="top", fontsize=8.4, color=color,
        bbox=dict(boxstyle="round,pad=0.28", facecolor=hs.PAPER, edgecolor=hs.MIST, lw=0.8),
        zorder=8,
    )


# ---------------------------------------------------------------------------
# Tutorial 1: Shoaling a swell from ocean to beach
# ---------------------------------------------------------------------------

def tut_shoaling_schematic():
    """Shelf bathymetry schematic with shortening swell and WKB shoaling coefficient K_s."""
    T = 12.0
    omega = 2.0 * np.pi / T
    x_km = np.linspace(0.0, 12.0, 500)
    d_x = 200.0 * (2.0 / 200.0) ** ((x_km / 12.0) ** 1.15)
    k_x = np.array([solve_k(omega, d) for d in d_x])
    cg_x = np.array([phase_and_group(k, d)[1] for k, d in zip(k_x, d_x)])
    cg_inf = G * T / (4.0 * np.pi)
    Ks_x = np.sqrt(cg_inf / cg_x)
    dx_m = (x_km[1] - x_km[0]) * 1000.0
    phi_x = np.cumsum(k_x) * dx_m * 0.065
    eta_nd = Ks_x * np.cos(phi_x)

    fig = plt.figure(figsize=(hs.WIDTH, 2.85), layout="constrained")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.35], width_ratios=[1.12, 1.0])
    a_top = fig.add_subplot(gs[0, 0])
    a_bot = fig.add_subplot(gs[1, 0], sharex=a_top)
    b = fig.add_subplot(gs[:, 1])

    a_top.fill_between(x_km, -1.85, eta_nd, color=hs.TEAL, alpha=0.10, zorder=0)
    a_top.axhline(0.0, color=hs.SLATE, ls=":", lw=0.8)
    a_top.plot(x_km, eta_nd, color=hs.NAVY, lw=1.35, label="Shoaling 12 s swell")
    a_top.set(xlim=(0.0, 12.0), ylim=(-1.75, 1.75), ylabel=r"$\eta / a_\infty$", yticks=[-1, 0, 1])
    a_top.tick_params(labelbottom=False)
    a_top.set_title("(a)  Shortening crests over shelf bed", loc="left", fontsize=9.2)

    a_bot.fill_between(x_km, -225.0, -d_x, color=hs.SAND, zorder=0)
    a_bot.fill_between(x_km, -d_x, 0.0, color=hs.TEAL, alpha=0.08, zorder=1)
    a_bot.plot(x_km, -d_x, color=hs.OCHRE, lw=1.6, label="Bed $z=-d(x)$")
    a_bot.axhline(0.0, color=hs.SLATE, ls=":", lw=0.8)
    stations = [200.0, 40.0, 15.0, 2.0]
    for dm, dy_lbl in zip(stations, (-22, -28, -28, -30)):
        idx = int(np.argmin(np.abs(d_x - dm)))
        a_bot.plot([x_km[idx], x_km[idx]], [-d_x[idx], 0.0], color=hs.WINE, ls="--", lw=0.9, zorder=3)
        a_bot.scatter([x_km[idx]], [-d_x[idx]], s=24, facecolor="white", edgecolor=hs.WINE, lw=1.2, zorder=4)
        ha = "left" if dm == 200.0 else ("right" if dm == 2.0 else "center")
        dx_off = 0.25 if dm == 200.0 else (-0.18 if dm == 2.0 else 0.0)
        a_bot.text(x_km[idx] + dx_off, -d_x[idx] + dy_lbl, f"{int(dm)} m", fontsize=8.0, color=hs.WINE, ha=ha)
    a_bot.set(xlim=(0.0, 12.0), ylim=(-235.0, 12.0), xlabel="Shoreward distance  $x$ (km)",
              ylabel="Depth  $z$ (m)", yticks=[-200, -100, 0])

    d_grid = np.geomspace(250.0, 1.5, 200)
    ks_grid = np.array([math.sqrt(cg_inf / phase_and_group(solve_k(omega, d), d)[1]) for d in d_grid])
    curve(b, 0, d_grid, ks_grid, r"Shoaling factor $K_s=\sqrt{c_{g,\infty}/c_g}$", 25)
    b.axhline(1.0, color=hs.SLATE, ls=":", lw=0.9)
    idx_min = int(np.argmin(ks_grid))
    b.scatter([d_grid[idx_min]], [ks_grid[idx_min]], s=34, color=hs.WINE, zorder=5)
    b.annotate(
        f"min $K_s={ks_grid[idx_min]:.3f}$\n($d\\approx{d_grid[idx_min]:.0f}$ m)",
        xy=(d_grid[idx_min], ks_grid[idx_min]), xytext=(95.0, 1.38),
        arrowprops=dict(arrowstyle="->", color=hs.WINE, lw=0.9),
        fontsize=8.0, color=hs.WINE, ha="center",
    )
    b.set(xscale="log", xlim=(250.0, 1.5), ylim=(0.82, 1.68),
          xlabel="Water depth  $d$ (m)", ylabel=r"Amplitude factor  $K_s$",
          xticks=[200, 40, 15, 2], xticklabels=["200", "40", "15", "2"])
    b.minorticks_off()
    b.set_title("(b)  Outer-shelf dip before nearshore rise", loc="left", fontsize=9.2)
    save(fig, "tut_shoaling_schematic",
         "Left panels, shoaling 12-second swell elevation above a coastal shelf bed tapering from 200 m to 2 m depth across four stations. Right panel, linear shoaling amplitude factor showing the outer-shelf minimum near 35 m before rising steeply nearshore.")


def tut_shoaling_capillary():
    """Gravity-capillary dispersion with density=1 trap and dimensionless Bond collapse."""
    d = 0.05
    lam_cm = np.geomspace(0.3, 30.0, 240)
    k = 2.0 * np.pi / (lam_cm * 1e-2)
    th = np.tanh(k * d)
    w_exact = np.sqrt((G * k + (SIGMA_WATER / RHO_FRESH) * k**3) * th)
    w_grav = np.sqrt(G * k * th)
    w_wrong = np.sqrt((G * k + (SIGMA_WATER / 1.0) * k**3) * th)

    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout="constrained")
    curve(a, 0, lam_cm, w_exact, r"Exact SI ($\rho=998.2$)", 30)
    curve(a, 2, lam_cm, w_grav, "Gravity only", 30)
    curve(a, 1, lam_cm, w_wrong, r"Wrong $\rho=1.0$ (27.3$\times$)", 30)
    k1 = 2.0 * np.pi / 0.01
    w1_ex = math.sqrt((G * k1 + (SIGMA_WATER / RHO_FRESH) * k1**3) * math.tanh(k1 * d))
    w1_wr = math.sqrt((G * k1 + SIGMA_WATER * k1**3) * math.tanh(k1 * d))
    a.axvline(1.0, color=hs.SLATE, ls=":", lw=0.9)
    a.scatter([1.0, 1.0], [w1_ex, w1_wr], s=30, color=[hs.NAVY, hs.WINE], zorder=5)
    a.set(xscale="log", yscale="log", xlim=(0.3, 30.0), ylim=(4.0, 1.2e5),
          xlabel=r"Wavelength  $\lambda$ (cm)", ylabel=r"Angular frequency  $\omega$ (rad/s)",
          xticks=[0.5, 1, 5, 20], xticklabels=["0.5", "1", "5", "20"])
    a.minorticks_off()
    a.set_title("(a)  SI capillary ripple vs. $\\rho=1$ trap", loc="left", fontsize=9.2)
    a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.08), ncol=1, fontsize=8.0)

    kd = np.geomspace(0.08, 60.0, 240)
    B_ripple = SIGMA_WATER / (RHO_FRESH * G * d * d)
    for i, (B, lbl) in enumerate([(0.0, "$B=0$ (gravity)"), (B_ripple, f"$B={B_ripple:.5f}$ (5 cm water)"), (1.0/3.0, "$B=1/3$")]):
        th2 = np.tanh(kd)
        f = kd + B * kd**3
        w = np.sqrt(f * th2)
        cg_nd = ((1.0 + 3.0 * B * kd**2) * th2 + f * (1.0 - th2**2)) / (2.0 * w)
        curve(b, i, kd, cg_nd, lbl, 30)
    kd1 = k1 * d
    th1 = math.tanh(kd1)
    f1 = kd1 + B_ripple * kd1**3
    w1 = math.sqrt(f1 * th1)
    cg1 = ((1.0 + 3.0 * B_ripple * kd1**2) * th1 + f1 * (1.0 - th1**2)) / (2.0 * w1)
    b.scatter([kd1], [cg1], s=42, facecolor="white", edgecolor=hs.WINE, lw=1.4, zorder=6, label="1 cm ripple (SI = scaled)")
    b.set(xscale="log", xlim=(0.08, 60.0), ylim=(0.15, 2.3),
          xlabel="Dimensionless wavenumber  $kd$", ylabel=r"Scaled group speed  $c_g/\sqrt{gd}$",
          xticks=[0.1, 1, 10, 50], xticklabels=["0.1", "1", "10", "50"])
    b.minorticks_off()
    b.set_title("(b)  Dimensionless Bond-number collapse", loc="left", fontsize=9.2)
    b.legend(loc="lower center", bbox_to_anchor=(0.5, 1.08), ncol=2, fontsize=7.6, columnspacing=0.8)
    save(fig, "tut_shoaling_capillary",
         "Left panel, angular frequency of fresh-water waves on 5 cm depth showing the 27.3-fold frequency inflation when unit density is mistakenly combined with SI surface tension at 1 cm wavelength. Right panel, dimensionless group speed curves for three inverse Bond numbers confirming exact collapse of the 1 cm ripple between SI and dimensionless units.")


def tut_shoaling_anim():
    """Animate a 12 s swell wave packet propagating and shoaling from 200 m to 2 m depth."""
    T = 12.0
    omega = 2.0 * np.pi / T
    # Visual shelf coordinate s in [0, 10] km with depth smoothly tapering 200 m -> 2 m
    x_km = np.linspace(0.0, 10.0, 560)
    d_x = 200.0 * (2.0 / 200.0) ** ((x_km / 10.0) ** 1.15)
    k_x = np.array([solve_k(omega, d) for d in d_x])
    c_x = np.array([phase_and_group(k, d)[0] for k, d in zip(k_x, d_x)])
    cg_x = np.array([phase_and_group(k, d)[1] for k, d in zip(k_x, d_x)])
    cg_inf = G * T / (4.0 * np.pi)
    Ks_x = np.sqrt(cg_inf / cg_x)

    # Integrate exact packet centre x_p(t) moving at local group velocity cg(d(x_p))
    # Travel across x in [0.9, 9.1] km using true physical time (about 900 s)
    dx_m = (x_km[1] - x_km[0]) * 1000.0
    # Visual carrier phase scaled so ~6-12 crests fit cleanly across the packet
    phi_space = np.cumsum(k_x) * dx_m * 0.055
    ts = np.linspace(0.0, 880.0, 48)
    xp_list = [1.0]
    for dt in np.diff(ts):
        xp = xp_list[-1]
        cg_loc = float(np.interp(xp, x_km, cg_x))
        xp_list.append(min(9.45, xp + (cg_loc * dt) / 1000.0))
    xp_arr = np.array(xp_list)

    def packet_state(idx):
        t = ts[idx]
        xp = xp_arr[idx]
        d_loc = float(np.interp(xp, x_km, d_x))
        c_loc = float(np.interp(xp, x_km, c_x))
        cg_loc = float(np.interp(xp, x_km, cg_x))
        ks_loc = float(np.interp(xp, x_km, Ks_x))
        sigma = 0.65 * (cg_loc / cg_inf) ** 0.55
        env = ks_loc * np.exp(-0.5 * ((x_km - xp) / sigma) ** 2)
        eta = env * np.cos(phi_space - omega * t * 0.55)
        return t, xp, d_loc, c_loc, cg_loc, env, eta

    # 1. Animated GIF (48 frames, fixed canvas)
    frames = []
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(hs.WIDTH, 3.25), dpi=150, sharex=True, layout="none",
        gridspec_kw={"height_ratios": [1.55, 1.0], "hspace": 0.14},
    )
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=0.11, right=0.97, top=0.87, bottom=0.15)
    for ax in (ax1, ax2):
        ax.set_facecolor(hs.PAPER)

    for idx in range(len(ts)):
        t, xp, d_loc, c_loc, cg_loc, env, eta = packet_state(idx)
        ax1.cla(); ax2.cla()
        ax1.set_facecolor(hs.PAPER); ax2.set_facecolor(hs.PAPER)
        ax1.fill_between(x_km, -env, env, color=hs.TEAL, alpha=0.10)
        ax1.plot(x_km, env, color=hs.WINE, ls="--", lw=1.1, label="Packet envelope ($c_g$)")
        ax1.plot(x_km, -env, color=hs.WINE, ls="--", lw=1.1)
        ax1.plot(x_km, eta, color=hs.NAVY, lw=1.35, label="Carrier surface $\\eta(x,t)$")
        ax1.axvline(xp, color=hs.SLATE, ls=":", lw=0.9)
        ax1.set(xlim=(0.0, 10.0), ylim=(-1.75, 1.75), ylabel=r"$\eta / a_\infty$")
        ax1.set_yticks([-1.5, 0, 1.5])
        ax1.tick_params(labelbottom=False)
        ax1.legend(loc="lower left", bbox_to_anchor=(0.0, 1.03), ncol=2, frameon=False, fontsize=8.4)
        badge(ax1, f"$t = {t:3.0f}$ s  |  $d = {d_loc:5.1f}$ m  |  $c_g = {cg_loc:4.2f}$ m/s", x=0.985, y=0.94)

        ax2.fill_between(x_km, -220.0, -d_x, color=hs.SAND)
        ax2.plot(x_km, -d_x, color=hs.OCHRE, lw=1.5)
        ax2.plot([xp, xp], [-d_loc, 0.0], color=hs.WINE, ls="--", lw=1.1)
        ax2.scatter([xp], [-d_loc], s=32, facecolor="white", edgecolor=hs.WINE, lw=1.3, zorder=5)
        ax2.set(xlim=(0.0, 10.0), ylim=(-220.0, 15.0), xlabel="Shoreward shelf distance  $x$ (km)",
                ylabel="Depth  $z$ (m)", yticks=[-200, -100, 0])
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    save_gif(frames, docs / "figures" / "tut_shoaling_anim.gif", fps=15, end_hold_ms=600, max_colors=64, dither=False)

    # 2. Synchronized static 4-panel montage SVG for Typst PDF manual & static toggle
    key_idxs = [0, 17, 34, 46]
    fig, axes = plt.subplots(1, 4, figsize=(hs.WIDTH, 2.35), layout="constrained", sharey=True)
    for k_i, (ax, idx) in enumerate(zip(axes, key_idxs)):
        t, xp, d_loc, c_loc, cg_loc, env, eta = packet_state(idx)
        ax.fill_between(x_km, -env, env, color=hs.TEAL, alpha=0.10)
        ax.plot(x_km, env, color=hs.WINE, ls="--", lw=0.95, label="Envelope ($c_g$)")
        ax.plot(x_km, -env, color=hs.WINE, ls="--", lw=0.95)
        ax.plot(x_km, eta, color=hs.NAVY, lw=1.1, label="Surface $\\eta/a_\\infty$")
        ax.axvline(xp, color=hs.SLATE, ls=":", lw=0.8)
        ax.set(xlim=(0.0, 10.0), ylim=(-1.75, 1.75), xticks=[0, 5, 10], xlabel="$x$ (km)")
        ax.set_title(f"$t={t:.0f}$ s\n$d={d_loc:.0f}$ m, $c_g={cg_loc:.1f}$", loc="left", fontsize=8.0)
        if k_i == 0:
            ax.set_ylabel(r"Scaled $\eta / a_\infty$")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=2, fontsize=8.5)
    save(fig, "tut_shoaling_anim",
         "Four snapshots of a 12-second swell packet shoaling from 200 m to 2 m depth, showing the outer-shelf group-speed peak near 40 m followed by rapid wavelength compression and amplitude growth nearshore.")


# ---------------------------------------------------------------------------
# Tutorial 2: Choosing a model for a realistic sea
# ---------------------------------------------------------------------------

def tut_regime_surfaces():
    """Dispersion speed curves (including custom BBM) and Graph vs Parametric overturning crest."""
    kd = np.geomspace(0.1, 13.0, 260)
    c_exact = np.sqrt(np.tanh(kd) / kd)
    c_serre = 1.0 / np.sqrt(1.0 + kd**2 / 3.0)
    beta = 2.0 / 15.0
    c_imp = np.sqrt((1.0 + 0.5 * beta * kd**2) / (1.0 + (1.0/3.0 + 0.5 * beta) * kd**2))
    c_bbm = 1.0 / (1.0 + kd**2 / 6.0)
    c_kdv = np.maximum(1.0 - kd**2 / 6.0, 0.0)

    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout="constrained")
    a.fill_between(kd, 0.90 * c_exact, 1.10 * c_exact, color=hs.SAND, alpha=0.8, label=r"$\pm 10\%$ guard band")
    a.plot(kd, c_exact, color=hs.INK, lw=1.5, label="Exact Airy")
    curve(a, 0, kd, c_imp, "Improved SGN", 32)
    curve(a, 2, kd, c_serre, "Serre (SGN)", 32)
    curve(a, 3, kd, c_bbm, "BBM (custom)", 32)
    mask_kdv = c_kdv > 0.02
    curve(a, 1, kd[mask_kdv], c_kdv[mask_kdv], "KdV", 25)
    a.axvline(1.0506, color=hs.SLATE, ls=":", lw=0.9)
    a.set(xscale="log", xlim=(0.1, 13.0), ylim=(0.0, 1.08),
          xlabel="Relative depth  $kd$", ylabel=r"Phase speed  $c/\sqrt{gd}$",
          xticks=[0.1, 0.5, 1, 3, 10], xticklabels=["0.1", "0.5", "1", "3", "10"])
    a.minorticks_off()
    a.set_title("(a)  Dispersion hierarchy across the band", loc="left", fontsize=9.2)
    a.legend(loc="lower left", fontsize=7.4, frameon=False, ncol=1)

    # Panel (b): GraphSurface failure vs ParametricSurface overturning plunging jet in a tank
    s = np.linspace(0.0, 1.0, 400)
    # Parametric plunging crest folding clearly past vertical (dx/ds < 0 on underside of jet)
    x_ov = 2.0 * np.pi * s + 1.05 * np.exp(-((s - 0.54) / 0.085) ** 2) * np.sin(2.6 * np.pi * (s - 0.45))
    z_ov = 0.58 * np.exp(-((s - 0.48) / 0.13) ** 2) - 0.08 * np.cos(2.0 * np.pi * s)
    x_gr = np.linspace(0.0, 2.0 * np.pi, 220)
    z_gr = 0.24 * np.cos(x_gr - 2.9) - 0.08
    b.fill_between([0.0, 2.0 * np.pi], -0.95, -0.75, color=hs.SAND, zorder=0)
    b.plot([0.0, 0.0, 2.0 * np.pi, 2.0 * np.pi], [0.72, -0.75, -0.75, 0.72], color=hs.INK, lw=1.2)
    b.plot(x_gr, z_gr, color=hs.TEAL, ls="--", lw=1.25, label="GraphSurface $z=\\eta(x)$")
    b.plot(x_ov, z_ov, color=hs.NAVY, lw=1.55, label="ParametricSurface $(x(s),z(s))$")
    dx_ds = np.gradient(x_ov, s)
    fold = dx_ds < 0
    assert np.any(fold), "Overturning curve must fold past vertical"
    b.plot(x_ov[fold], z_ov[fold], color=hs.WINE, lw=2.5, label="Folded overhang (throws)")
    x_mid = float(np.median(x_ov[fold]))
    b.axvline(x_mid, color=hs.WINE, ls=":", lw=1.0)
    b.set(xlim=(-0.25, 2.0 * np.pi + 0.25), ylim=(-0.95, 0.78),
          xlabel="Tank coordinate  $x$", ylabel="Vertical level  $z$",
          xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"])
    b.set_title("(b)  Graph limit vs. overturning surface", loc="left", fontsize=9.2)
    b.legend(loc="lower center", bbox_to_anchor=(0.5, 1.07), ncol=1, fontsize=7.6)
    save(fig, "tut_regime_surfaces",
         "Left panel, linear phase-speed ratios across relative depth comparing exact Airy dispersion against improved Serre, classical Serre, custom BBM, and KdV inside the 10 per cent guard band. Right panel, single-valued GraphSurface compared with an overturning ParametricSurface crest whose folded overhang triggers OverturningSurfaceError.")


def tut_regime_anim():
    """Animate the exact 80-mode 7 s Pierson-Moskowitz sea under Airy vs Serre vs Improved SGN."""
    depth = 10.0
    wp = 2.0 * np.pi / 7.0
    ws = np.linspace(0.5 * wp, 4.0 * wp, 80)
    ks = np.array([solve_k(w, depth) for w in ws])
    raw = ws ** (-5) * np.exp(-1.25 * (wp / ws) ** 4)
    vars_ = raw / np.sum(raw)
    Hs = 1.6
    # Deterministic phases so crest focuses cleanly near centre at t = 0
    rng = np.random.default_rng(2026)
    phases = rng.uniform(0.0, 2.0 * np.pi, size=len(ks))
    amps = np.sqrt(2.0 * (Hs / 4.0) ** 2 * vars_)

    kd = ks * depth
    c0 = math.sqrt(G * depth)
    w_exact = ws
    w_serre = ks * c0 / np.sqrt(1.0 + kd**2 / 3.0)
    beta = 2.0 / 15.0
    w_imp = ks * c0 * np.sqrt((1.0 + 0.5 * beta * kd**2) / (1.0 + (1.0/3.0 + 0.5 * beta) * kd**2))

    x = np.linspace(0.0, 120.0, 420)
    kx = np.outer(ks, x) + phases[:, None]

    def field_at(t):
        eta_ex = amps @ np.cos(kx - w_exact[:, None] * t)
        eta_sr = amps @ np.cos(kx - w_serre[:, None] * t)
        eta_im = amps @ np.cos(kx - w_imp[:, None] * t)
        return eta_ex, eta_sr, eta_im

    ts = np.linspace(0.0, 24.0, 40)
    frames = []
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(hs.WIDTH, 3.15), dpi=130, sharex=True, layout="none",
        gridspec_kw={"height_ratios": [1.7, 1.0], "hspace": 0.14},
    )
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=0.11, right=0.97, top=0.86, bottom=0.15)

    for t in ts:
        eta_ex, eta_sr, eta_im = field_at(t)
        err_sr = eta_sr - eta_ex
        err_im = eta_im - eta_ex
        rms_sr = float(np.sqrt(np.mean(err_sr**2)) / (Hs / 4.0)) * 100.0
        rms_im = float(np.sqrt(np.mean(err_im**2)) / (Hs / 4.0)) * 100.0

        ax1.cla(); ax2.cla()
        ax1.set_facecolor(hs.PAPER); ax2.set_facecolor(hs.PAPER)
        ax1.plot(x, eta_ex, color=hs.NAVY, lw=1.4, label="Exact Airy")
        ax1.plot(x, eta_sr, color=hs.WINE, ls="--", lw=1.25, label="Serre (refused, 11.7%)")
        ax1.plot(x, eta_im, color=hs.TEAL, ls="-.", lw=1.2, label="Improved SGN (2.8%)")
        ax1.set(xlim=(0.0, 120.0), ylim=(-1.35, 1.85), ylabel=r"Elevation  $\eta$ (m)")
        ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.03), ncol=3, frameon=False, fontsize=8.0, columnspacing=1.0)
        badge(ax1, f"$t = {t:4.1f}$ s  |  RMS err: Serre {rms_sr:4.1f}%, Improved {rms_im:3.1f}%", x=0.985, y=0.95)

        ax2.axhline(0.0, color=hs.SLATE, ls=":", lw=0.8)
        ax2.plot(x, err_sr, color=hs.WINE, ls="--", lw=1.15)
        ax2.plot(x, err_im, color=hs.TEAL, ls="-.", lw=1.15)
        ax2.set(xlim=(0.0, 120.0), ylim=(-0.95, 0.95), xlabel="Horizontal position  $x$ (m)",
                ylabel=r"$\eta_{\mathrm{model}}-\eta_{\mathrm{exact}}$")
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    save_gif(frames, docs / "figures" / "tut_regime_anim.gif", fps=13, end_hold_ms=500, max_colors=40, dither=False)

    # Synchronized 4-panel static snapshot SVG
    snap_t = [0.0, 8.0, 16.0, 24.0]
    fig, axes = plt.subplots(1, 4, figsize=(hs.WIDTH, 2.35), layout="constrained", sharey=True)
    for j, (ax, t) in enumerate(zip(axes, snap_t)):
        eta_ex, eta_sr, eta_im = field_at(t)
        ax.plot(x, eta_ex, color=hs.NAVY, lw=1.2, label="Exact Airy")
        ax.plot(x, eta_sr, color=hs.WINE, ls="--", lw=1.05, label="Serre (refused)")
        ax.plot(x, eta_im, color=hs.TEAL, ls="-.", lw=1.05, label="Improved SGN")
        ax.set(xlim=(0.0, 120.0), ylim=(-1.3, 1.4), xticks=[0, 60, 120], xlabel="$x$ (m)")
        rms_sr = float(np.sqrt(np.mean((eta_sr - eta_ex)**2)) / (Hs / 4.0)) * 100.0
        ax.set_title(f"$t={t:.0f}$ s\nSerre err {rms_sr:.0f}%", loc="left", fontsize=8.0)
        if j == 0:
            ax.set_ylabel(r"Elevation  $\eta$ (m)")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=3, fontsize=8.3)
    save(fig, "tut_regime_anim",
         "Four snapshots of the 80-mode 7-second Pierson-Moskowitz sea in 10 m depth comparing exact linear propagation against classical Serre-Green-Naghdi (which accumulates high-frequency phase dispersion) and improved Serre-Green-Naghdi.")


# ---------------------------------------------------------------------------
# Tutorial 3: Building a symmetric, differentiable solver
# ---------------------------------------------------------------------------

def _lattice_lap(u, h):
    return (np.roll(u, -1) - 2.0 * u + np.roll(u, 1)) / (h * h)


def _lattice_res(u, h, gamma=1.5):
    return 1j * (_lattice_lap(u, h) + gamma * (np.abs(u) ** 2) * u)


def _lattice_adj(u, w, h, gamma=1.5):
    return -1j * _lattice_lap(w, h) + 1j * gamma * (-2.0 * (np.abs(u) ** 2) * w + (u ** 2) * np.conj(w))


def _revolve_schedule(m, s):
    """Exact Griewank-Walther binomial checkpoint schedule matching WaterWaveBase."""
    def beta(sn, r):
        if sn < 0 or r < 0:
            return 0
        return math.comb(sn + r, sn)

    def min_reps(steps, sn):
        r = 0
        while beta(sn, r) < steps:
            r += 1
        return r

    def split_step(steps, sn):
        if sn <= 1 or steps <= 1:
            return 1
        r = min_reps(steps, sn)
        t_lo = beta(sn, r - 1)
        return max(1, min(steps - 1, t_lo))

    actions = []
    def rec(start, finish, avail_slots):
        steps = finish - start
        if steps <= 0:
            return
        if steps == 1:
            actions.append(("reverse", start, finish, 0))
            return
        if not avail_slots:
            for k in range(finish - 1, start - 1, -1):
                actions.append(("reverse", k, k + 1, 0))
            return
        slot = avail_slots[0]
        actions.append(("store", start, start, slot))
        mid = start + split_step(steps, len(avail_slots))
        actions.append(("advance", start, mid, 0))
        rec(mid, finish, avail_slots[1:])
        actions.append(("restore", start, start, slot))
        rec(start, mid, avail_slots)

    rec(0, m, list(range(1, s + 1)))
    return actions


def tut_solver_symmetries():
    """Three-panel symmetry illustration of the 16-site focusing discrete NLS lattice."""
    n = 16
    j = np.arange(n)
    x = 2.0 * np.pi * j / n
    u0 = (0.4 * np.cos(x) + 0.15) + 1j * (0.25 * np.sin(2.0 * x) - 0.1)
    theta = np.pi / 3.0
    u_rot = np.exp(1j * theta) * u0
    gen = 1j * u0
    u_refl = np.roll(u0[::-1], 1)
    u_trev = np.conj(u0)

    fig, (a, b, c) = plt.subplots(1, 3, figsize=(hs.WIDTH, 2.45), layout="constrained")
    # (a) PhaseRotation in complex plane
    a.scatter(u0.real, u0.imag, s=24, facecolor="white", edgecolor=hs.NAVY, lw=1.2, label="$u_j$")
    a.scatter(u_rot.real, u_rot.imag, s=22, marker="s", facecolor="white", edgecolor=hs.WINE, lw=1.1, label=r"$e^{i\pi/3}u_j$")
    for k in range(0, n, 2):
        a.annotate("", xy=(u0[k].real + 0.28 * gen[k].real, u0[k].imag + 0.28 * gen[k].imag),
                   xytext=(u0[k].real, u0[k].imag),
                   arrowprops=dict(arrowstyle="->", color=hs.TEAL, lw=0.85, shrinkA=1, shrinkB=0))
    a.axhline(0, color=hs.MIST, lw=0.7); a.axvline(0, color=hs.MIST, lw=0.7)
    a.set_aspect("equal", adjustable="box")
    a.set(xlim=(-0.72, 0.72), ylim=(-0.72, 0.72), xlabel=r"$\mathrm{Re}\,u_j$", ylabel=r"$\mathrm{Im}\,u_j$")
    a.set_title("(a)  PhaseRotation", loc="left", fontsize=8.8)
    a.legend(loc="lower left", fontsize=7.2, frameon=False)

    # (b) SpatialReflection
    b.plot(x, u0.imag, color=hs.NAVY, lw=1.25, marker="o", ms=3.2, mfc="white", label=r"$\mathrm{Im}\,u(x)$")
    b.plot(x, u_refl.imag, color=hs.WINE, ls="--", lw=1.2, marker="s", ms=3.0, mfc="white", label=r"$\mathrm{Im}\,S u(x)$")
    b.set(xlim=(0, 2*np.pi), ylim=(-0.42, 0.56), xlabel="$x$", ylabel=r"$\mathrm{Im}\,u$",
          xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"])
    b.set_title("(b)  SpatialReflection", loc="left", fontsize=8.8)
    b.legend(loc="upper center", ncol=2, fontsize=7.0, frameon=False, columnspacing=0.6)

    # (c) TimeReversal
    c.plot(x, u0.imag, color=hs.NAVY, lw=1.25, marker="o", ms=3.2, mfc="white", label=r"$\mathrm{Im}\,u$")
    c.plot(x, u_trev.imag, color=hs.TEAL, ls="-.", lw=1.2, marker="D", ms=3.0, mfc="white", label=r"$\mathrm{Im}\,\overline{u}$")
    c.set(xlim=(0, 2*np.pi), ylim=(-0.42, 0.56), xlabel="$x$",
          xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"])
    c.set_title("(c)  TimeReversal", loc="left", fontsize=8.8)
    c.legend(loc="upper center", ncol=2, fontsize=7.0, frameon=False, columnspacing=0.6)
    save(fig, "tut_solver_symmetries",
         "Three discrete symmetries of the 16-site focusing envelope lattice: phase rotation with tangent Goldstone arrows in the complex plane, spatial reflection about the origin, and complex-conjugate time reversal.")


def tut_solver_anim():
    """Animate 64-step wave envelope evolution and 4-slot Griewank-Walther checkpointed reversal."""
    n = 16
    h = 2.0 * np.pi / n
    dt = 0.01
    m, s = 64, 4
    j = np.arange(n)
    x = 2.0 * np.pi * j / n
    u0 = (0.4 * np.cos(x) + 0.15) + 1j * (0.25 * np.sin(2.0 * x) - 0.1)
    target = 0.9 * u0

    # Precompute full forward trajectory and trace checkpointing schedule events
    U = [u0.copy()]
    for _ in range(m):
        U.append(U[-1] + dt * _lattice_res(U[-1], h))

    actions = _revolve_schedule(m, s)
    # Execute schedule and record rich snapshots at evenly sampled event milestones
    slots = {}
    w = np.zeros_like(u0)
    first_rev = True
    cur_k = 0
    rev_done = m
    events = []
    for act, st, tg, sl in actions:
        if act == "store":
            slots[sl] = st
            events.append((act, st, tg, sl, dict(slots), cur_k, rev_done, w.copy()))
        elif act == "advance":
            cur_k = tg
            events.append((act, st, tg, sl, dict(slots), cur_k, rev_done, w.copy()))
        elif act == "restore":
            cur_k = slots[sl]
            events.append((act, st, tg, sl, dict(slots), cur_k, rev_done, w.copy()))
        elif act == "reverse":
            cur_k = st
            if first_rev:
                w = U[st + 1] - target
                first_rev = False
            w = w + dt * _lattice_adj(U[st], w, h)
            rev_done = st
            events.append((act, st, tg, sl, dict(slots), cur_k, rev_done, w.copy()))

    # Sample 48 crisp frames across the full schedule (always including first and last)
    idxs = np.unique(np.round(np.linspace(0, len(events) - 1, 48)).astype(int))
    max_w = max(np.max(np.abs(ev[7])) for ev in events) + 1e-12
    x_plot = np.append(x, 2.0 * np.pi)

    frames = []
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(hs.WIDTH, 3.25), dpi=150, layout="none",
        gridspec_kw={"height_ratios": [1.55, 1.0], "hspace": 0.42},
    )
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=0.11, right=0.97, top=0.86, bottom=0.15)

    for idx in idxs:
        act, st, tg, sl, sl_map, cur_k, rev_done, w_cur = events[idx]
        u_amp = np.abs(U[cur_k])
        w_amp = np.abs(w_cur) / max_w * 0.65
        ax1.cla(); ax2.cla()
        ax1.set_facecolor(hs.PAPER); ax2.set_facecolor(hs.PAPER)
        ax1.plot(x_plot, np.append(u_amp, u_amp[0]), color=hs.NAVY, lw=1.45, label=r"Forward envelope $|u(x,t_k)|$")
        ax1.plot(x_plot, np.append(w_amp, w_amp[0]), color=hs.WINE, ls="--", lw=1.3, label=r"Scaled adjoint $|w(x,t_k)|$")
        ax1.set(xlim=(0.0, 2.0 * np.pi), ylim=(0.0, 0.85), xlabel="Periodic lattice  $x$",
                ylabel="Amplitude", xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"])
        ax1.legend(loc="lower center", bbox_to_anchor=(0.5, 1.03), ncol=2, frameon=False, fontsize=8.4)
        badge(ax1, f"step $k={cur_k:2d}/64$  |  {act}  |  reversed ${64-rev_done:2d}/64$", x=0.985, y=0.94)

        # Bottom timeline bar: 4 checkpoint slots staggered vertically so adjacent labels never collide
        ax2.plot([0, m], [0.45, 0.45], color=hs.MIST, lw=4.0, solid_capstyle="round", zorder=1)
        if rev_done < m:
            ax2.plot([rev_done, m], [0.45, 0.45], color=hs.WINE, lw=4.5, solid_capstyle="butt", zorder=2)
        if act == "advance":
            ax2.annotate("", xy=(tg, 0.45), xytext=(st, 0.45),
                         arrowprops=dict(arrowstyle="-|>", color=hs.NAVY, lw=1.6), zorder=3)
        ax2.scatter([cur_k], [0.45], s=48, color=hs.NAVY, zorder=5)
        y_offsets = {1: 0.78, 2: 0.98, 3: 0.14, 4: 0.78}
        for slot_id, k_stored in sorted(sl_map.items()):
            ax2.scatter([k_stored], [0.45], marker="s", s=50, facecolor="white",
                        edgecolor=hs.OCHRE, lw=1.4, zorder=6)
            ytxt = y_offsets.get(slot_id, 0.80)
            va = "bottom" if ytxt > 0.45 else "top"
            ax2.text(k_stored, ytxt, f"s{slot_id}", ha="center", va=va, fontsize=7.4, color=hs.OCHRE)
        ax2.set(xlim=(-2, 66), ylim=(-0.12, 1.28), xlabel="Discrete time step  $k$  (4 checkpoint slots)",
                yticks=[], xticks=[0, 16, 32, 48, 64])
        ax2.spines["left"].set_visible(False)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    save_gif(frames, docs / "figures" / "tut_solver_anim.gif", fps=14, end_hold_ms=700, max_colors=64, dither=False)

    # Synchronized 4-panel static snapshot SVG
    snap_idxs = [0, len(events) // 3, (2 * len(events)) // 3, len(events) - 1]
    fig, axes = plt.subplots(1, 4, figsize=(hs.WIDTH, 2.35), layout="constrained", sharey=True)
    for j_i, (ax, idx) in enumerate(zip(axes, snap_idxs)):
        act, st, tg, sl, sl_map, cur_k, rev_done, w_cur = events[idx]
        u_amp = np.abs(U[cur_k])
        w_amp = np.abs(w_cur) / max_w * 0.65
        ax.plot(x_plot, np.append(u_amp, u_amp[0]), color=hs.NAVY, lw=1.2, label=r"$|u(x,t_k)|$")
        ax.plot(x_plot, np.append(w_amp, w_amp[0]), color=hs.WINE, ls="--", lw=1.1, label=r"Scaled $|w(x,t_k)|$")
        ax.set(xlim=(0.0, 2.0 * np.pi), ylim=(0.0, 0.85),
               xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"], xlabel="$x$")
        ax.set_title(f"$k={cur_k}$ ({act})\nrev {64-rev_done}/64", loc="left", fontsize=8.0)
        if j_i == 0:
            ax.set_ylabel("Amplitude")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="outside upper center", ncol=2, fontsize=8.4)
    save(fig, "tut_solver_anim",
         "Four stages of the 64-step, 4-slot Griewank-Walther binomial checkpointing sweep on the focusing discrete NLS lattice, showing forward envelope recomputation and backward adjoint propagation.")


# ---------------------------------------------------------------------------
# Tutorial 4: Running fast in single precision safely
# ---------------------------------------------------------------------------

def tut_precision_ladder():
    """Required significand bits vs condition number and 3-stage escalation timeline."""
    tau = 1e-4
    kappa = np.geomspace(1.0, 1e16, 240)
    # p_min = ceil(log2((2 + tau) * kappa / tau))
    bits = np.ceil(np.log2((2.0 + tau) * kappa / tau))

    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout="constrained")
    a.axhspan(0, 24, color=hs.TEAL, alpha=0.10)
    a.axhspan(24, 53, color=hs.SAND, alpha=0.55)
    a.axhspan(53, 82, color=hs.WINE, alpha=0.08)
    a.plot(kappa, bits, color=hs.NAVY, lw=1.55, label=r"$p_{\min}(\kappa)$ ($\tau=10^{-4}$)")
    for y_b, x_b, lbl, col in [(24, 3e10, "Float32 (24 b)", hs.TEAL), (53, 2.5, "Float64 (53 b)", hs.OCHRE)]:
        a.axhline(y_b, color=col, ls="--", lw=1.0)
        a.text(x_b, y_b + 1.5, lbl, fontsize=7.6, color=col)
    a.scatter([1e13], [58], s=42, color=hs.WINE, zorder=5)
    a.annotate(r"$\kappa=10^{13}\to 58$ b" + "\n(BigFloat / exhausted)",
               xy=(1e13, 58), xytext=(1.5e7, 67),
               arrowprops=dict(arrowstyle="->", color=hs.WINE, lw=0.9),
               fontsize=7.6, color=hs.WINE, ha="center")
    a.set(xscale="log", xlim=(1.0, 1e16), ylim=(8, 78),
          xlabel=r"Condition number  $\kappa$", ylabel="Required significand bits",
          xticks=[1, 1e4, 1e8, 1e12, 1e16])
    a.minorticks_off()
    a.set_title("(a)  Significand-bit rungs along $\\kappa$", loc="left", fontsize=9.2)

    stages = np.arange(3)
    labels = ["Calm\n($\\kappa=20$)", "Steep\n(tail 5%)", "Narrow\n($\\kappa=10^{13}$)"]
    rung_esc = [0, 1, 2]
    rung_warn = [0, 0, 0]
    rung_gpu = [0, 1, 1]
    b.step(stages, rung_esc, where="mid", color=hs.NAVY, lw=1.7, marker="o", ms=5.5, mfc="white", label="mode = :escalate")
    b.step(stages, rung_gpu, where="mid", color=hs.TEAL, ls="-.", lw=1.35, marker="D", ms=4.8, mfc="white", label="GPU ladder (:exhausted)")
    b.step(stages, rung_warn, where="mid", color=hs.WINE, ls="--", lw=1.35, marker="s", ms=4.8, mfc="white", label="mode = :warn")
    b.text(2.0, 1.14, ":exhausted", fontsize=7.6, color=hs.TEAL, ha="center")
    b.set(xlim=(-0.35, 2.35), ylim=(-0.35, 2.45), xticks=stages, xticklabels=labels,
          yticks=[0, 1, 2], yticklabels=["Float32", "Float64", "BigFloat"],
          ylabel="Active scalar precision")
    b.set_title("(b)  Three-stage policy comparison", loc="left", fontsize=9.2)
    b.legend(loc="upper left", fontsize=7.4, frameon=False)
    save(fig, "tut_precision_ladder",
         "Left panel, required significand bits against condition number showing Float32 and Float64 ceilings and the 58-bit jump at condition number 10 to the 13. Right panel, active scalar precision across calm, steep, and ill-conditioned stages under automatic escalation, warning-only mode, and a GPU-only ladder.")


def tut_precision_anim():
    """Animate steepening periodic wave triggering spectral_tail_ratio escalation Float32 -> Float64."""
    N = 128
    x = np.linspace(0.0, 2.0 * np.pi, N, endpoint=False)
    ks = np.arange(1, 33)
    alphas = np.geomspace(0.25, 0.035, 44)
    tail_mask = ks >= 22  # upper third of 1..32

    def state_at(alpha):
        # Centred analytic Poisson wave peaking cleanly at x = pi
        coeffs = np.exp(-alpha * ks)
        e_exact = coeffs ** 2
        tail_ratio = float(np.sum(e_exact[tail_mask]) / np.sum(e_exact))
        escalated = tail_ratio > 0.01
        eta = np.sum(coeffs[:, None] * np.cos(np.outer(ks, x - np.pi)), axis=0)
        eta = eta / np.max(np.abs(eta))
        return eta, e_exact, tail_ratio, escalated

    frames = []
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.95), dpi=150, layout="none")
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=0.10, right=0.98, top=0.84, bottom=0.18, wspace=0.34)
    x_plot = np.append(x, 2.0 * np.pi)

    for alpha in alphas:
        eta, e_ex, tr, esc = state_at(alpha)
        a.cla(); b.cla()
        a.set_facecolor(hs.PAPER); b.set_facecolor(hs.PAPER)
        col = hs.NAVY if esc else hs.WINE
        a.plot(x_plot, np.append(eta, eta[0]), color=col, lw=1.55)
        a.fill_between(x_plot, -0.35, np.append(eta, eta[0]), color=col, alpha=0.09)
        a.set(xlim=(0.0, 2.0 * np.pi), ylim=(-0.35, 1.25), xlabel="Position  $x$",
              ylabel="Scaled elevation", xticks=[0, np.pi, 2*np.pi], xticklabels=["0", "$\\pi$", "$2\\pi$"])
        a.set_title(f"(a)  Steepening crest ($\\alpha={alpha:.3f}$)", loc="left", fontsize=9.0)
        status = "Float64 (:escalate)" if esc else "Float32 (:keep)"
        badge(a, status, x=0.97, y=0.95, color=col)

        b.axvspan(22, 32, color=hs.SAND, alpha=0.85, zorder=0)
        b.plot(ks, e_ex, color=col, lw=1.6, label=r"Modal energy $|c_k|^2$")
        b.fill_between(ks[tail_mask], 1e-9, e_ex[tail_mask], color=col, alpha=0.18)
        b.text(27.0, 1.5e-8, "upper\nthird", fontsize=7.6, color=hs.SLATE, ha="center")
        b.set(yscale="log", xlim=(1, 32), ylim=(1e-9, 4.0), xlabel="Wavenumber  $k$",
              ylabel=r"Modal energy  $|c_k|^2$", xticks=[1, 10, 22, 32],
              yticks=[1e-8, 1e-6, 1e-4, 1e-2, 1e0])
        b.minorticks_off()
        b.set_title("(b)  Upper-third tail monitor", loc="left", fontsize=9.0)
        b.text(
            0.04, 0.08, f"tail = {100*tr:5.2f}% (limit 1.0%)", transform=b.transAxes,
            ha="left", va="bottom", fontsize=8.2, color=col,
            bbox=dict(boxstyle="round,pad=0.28", facecolor=hs.PAPER, edgecolor=hs.MIST, lw=0.8),
            zorder=8,
        )
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    save_gif(frames, docs / "figures" / "tut_precision_anim.gif", fps=14, end_hold_ms=650, max_colors=64, dither=False)

    # Synchronized 4-panel static snapshot SVG
    snap_alphas = [0.25, 0.12, 0.08, 0.04]
    fig, axes = plt.subplots(1, 4, figsize=(hs.WIDTH, 2.38), layout="constrained", sharey=True)
    for j, (ax, alpha) in enumerate(zip(axes, snap_alphas)):
        eta, e_ex, tr, esc = state_at(alpha)
        col = hs.NAVY if esc else hs.WINE
        ax.axvspan(22, 32, color=hs.SAND, alpha=0.85, zorder=0)
        ax.plot(ks, e_ex, color=col, lw=1.35)
        ax.fill_between(ks[tail_mask], 1e-9, e_ex[tail_mask], color=col, alpha=0.18)
        ax.set(yscale="log", xlim=(1, 32), ylim=(1e-9, 4.0), xticks=[1, 16, 32],
               yticks=[1e-8, 1e-6, 1e-4, 1e-2, 1e0], xlabel="$k$")
        ax.minorticks_off()
        tag = "Float64" if esc else "Float32"
        ax.set_title(f"$\\alpha={alpha:.2f}$ ({tag})\ntail {100*tr:.2f}%", loc="left", fontsize=7.9)
        if j == 0:
            ax.set_ylabel(r"Modal energy $|c_k|^2$")
    save(fig, "tut_precision_anim",
         "Four stages of spectral steepening as decay parameter alpha drops from 0.25 to 0.04: once the shaded upper-third modal energy exceeds 1 per cent, automatic escalation promotes the domain from Float32 to Float64.")


# Tutorial 5. Read the same fixed-gauge rates and flags as the Julia examples.

def breaking_figure(fig, key, description):
    problems = hs.check_overlaps(fig)
    if problems:
        raise ValueError((key, problems))
    save(fig, key, description)
    svg = docs / "figures" / (key + ".svg")
    svg.write_text("".join(s for s in svg.read_text().splitlines(keepends=True) if s.strip()))


def tut_breaking(r):
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.83), layout="constrained")
    time = np.arange(-6, 1) / 4
    a.axhspan(0.85, 0.86, color=hs.SAND)
    curve(a, 0, time, 4 / (4 - 0.65 * time), "Crest ratio", 1)
    a.axhline(0.855, color=hs.WINE, ls="--", lw=1.1, label="Limit")
    a.set(xlim=(-1.56, 0.06), ylim=(0.78, 1.02), xlabel="Time from equality  (s)",
          ylabel=r"Flux ratio  $B_x$", xticks=[-1.5, -1, -0.5, 0],
          yticks=[0.8, 0.855, 0.925, 1])
    curve(b, 0, r["t"], r["rate"], "Rise", 20)
    curve(b, 1, r["t"], r["bci"], "BCI +0.6", 20)
    curve(b, 2, r["t"], r["undertow_bci"], "BCI −0.6", 20)
    b.set(xlim=(-0.08, 4.08), ylim=(0.55, 3.62), xlabel="Beach time  (s)",
          ylabel="Rate or BCI  (m/s)", xticks=[0, 1, 2, 3, 4], yticks=[1, 2, 3])
    for ax, n in ((a, 2), (b, 3)):
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=n,
                  fontsize=8.2, handlelength=1.65, columnspacing=0.9, handletextpad=0.45)
    breaking_figure(fig, "tut_breaking",
                    "A sampled crest first crosses the flux threshold one second before "
                    "speed equality. On the beach the rise crosses the BCI for a following "
                    "current and stays below the BCI for an opposing current.")


def tut_breaking_criteria(r):
    t = r["t"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.85), layout="constrained")
    curve(a, 0, t, r["rate"] / np.sqrt(r["g"] * r["H"]), "Scaled rise", 20)
    curve(a, 1, t, r["gamma"], r"Limit $\gamma$", 20)
    a.set(ylim=(0.08, 0.72), yticks=[0.15, 0.4, 0.65],
          ylabel=r"Rate / $\sqrt{gH}$")
    a.legend(loc="lower center", bbox_to_anchor=(0.5, 1.01), ncol=2,
             columnspacing=1.1, fontsize=8.2)
    labels = ("Slope", "Rate", "Crest", "BCI")
    for k, name in enumerate(("slope", "rate", "crest", "bci")):
        flag = r[name + "_flag"].astype(bool)
        i = np.flatnonzero(flag)[0]
        if not flag[i:].all():
            raise ValueError(f"Non-contiguous active samples for {name}")
        b.hlines(k, t[i], t[-1], color=hs.SERIES[k],
                 linewidth=5, capstyle="butt")
        b.plot(t[i], k, marker=hs.MARKERS[k], color=hs.SERIES[k],
               markerfacecolor=hs.PAPER, ms=4.7, mew=1.15)
        b.text(t[i] - 0.2, k, f"{t[i]:.2f}", fontsize=8.2, ha="right", va="center",
               color=hs.INK)
    b.set(ylim=(3.55, -0.55), yticks=range(4), yticklabels=labels)
    b.set_title("First active sample  (s)", fontsize=9.1, pad=9)
    for ax in (a, b):
        ax.set(xlim=(-0.07, 4.1), xlabel="Beach time  (s)", xticks=[0, 1, 2, 3, 4])
    breaking_figure(fig, "tut_breaking_criteria",
                    "The slope starts the event at 1.55 s. The scaled rise meets the "
                    "age-dependent threshold at 2.60 s. The crest and BCI tests first "
                    "pass at 3.35 and 3.75 s in this prescribed record.")


def beach_view(ax, row, compact=False):
    # Differentiate eta = A exp(-q²/2) at fixed x. The front station q = 1
    # moves with the wave. Insert it exactly in the drawing grid.
    X, A, w = row["X"], row["A"], row["w"]
    x = np.unique(np.r_[np.linspace(0, 18, 721), X, X + w])
    q = (x - X) / w
    eta = A * np.exp(-0.5 * q**2)
    bed = x / 10 - 2.3
    slope = eta * q / w
    rate = eta * (0.1 / A + q * (row["c"] - 0.18 * q) / w)
    mask = (q >= 0) & ((slope >= 0.35) |
                       (rate >= row["gamma"] * np.sqrt(row["g"] * (eta - bed))))
    station = np.searchsorted(x, X + w)
    if (not np.allclose([rate[station], slope[station], eta[station] - bed[station]],
                        [row["rate"], row["slope"], row["H"]], rtol=1e-12, atol=1e-14)
            or mask[station] != bool(row["active"])):
        raise ValueError(f"Wave and Julia record disagree at t = {row['t']}")
    ax.set_facecolor(hs.PAPER)
    ax.fill_between(x, -2.42, bed, color=hs.SAND)
    ax.fill_between(x, bed, eta, color=hs.TEAL, alpha=0.13)
    ax.plot(x, bed, color=hs.OCHRE, lw=1.1)
    ax.plot(x, eta, color=hs.NAVY, lw=1.35)
    ax.plot(x, np.where(mask, eta, np.nan), color=hs.WINE, lw=3.3)
    ax.plot(X, A, "o", color=hs.NAVY, ms=3.8)
    ax.plot(x[station], eta[station], "s", mfc=hs.PAPER, ms=4, mew=1.2,
            color=hs.WINE if row["active"] else hs.SLATE)
    ax.set(xlim=(0, 18), ylim=(-2.42, 0.95), xticks=[0, 6, 12, 18],
           yticks=[-2, -1, 0] if not compact else [-2, 0])
    ax.tick_params(labelsize=8)


def tut_breaking_anim(r):
    t = r["t"]
    fig = plt.figure(figsize=(hs.WIDTH, 4.1), dpi=160, layout="none")
    fig.patch.set_facecolor(hs.PAPER)
    main = fig.add_axes([0.11, 0.55, 0.85, 0.35])
    charts = [fig.add_axes([0.11 + 0.31*i, 0.125, 0.23, 0.21]) for i in range(3)]
    series = ((r["Bx"], 0.855, (0.45, 1.07), [0.5, 0.855, 1], r"Crest  $B_x$"),
              (r["rate"] / r["bci"], 1, (0.18, 1.2), [0.3, 0.6, 1], r"Rise  $\eta_t$/BCI"),
              (r["gamma"], None, (0.07, 0.73), [0.15, 0.4, 0.65], r"Limit  $\gamma$"))
    markers = []
    for j, (ax, (values, threshold, limits, ticks, title)) in enumerate(zip(charts, series)):
        ax.set_facecolor(hs.PAPER)
        ax.set(xlim=(-0.1, 4.1), xticks=[0, 2, 4], ylim=limits, yticks=ticks)
        ax.tick_params(labelsize=7.5, pad=2)
        ax.set_xlabel("Time  (s)", fontsize=8.0, labelpad=1.2)
        if threshold is not None:
            ax.axhline(threshold, color=hs.WINE, ls="--", lw=0.9)
        color = hs.NAVY if j < 2 else hs.TEAL
        line, = ax.plot([], [], lw=1.45, color=color)
        dot, = ax.plot([], [], "o", ms=4, color=color)
        markers.append((line, dot, values, title))
    frames = []
    for i, row in enumerate(r):
        main.clear()
        beach_view(main, row)
        main.set_ylabel("Height  (m)", fontsize=8.7)
        main.set_xlabel("Shoreward distance  (m)", fontsize=8.6, labelpad=1.2)
        main.set_title(f"Steepening front    {t[i]:.2f} s", loc="left", fontsize=10, pad=6)
        state = "on" if row["active"] else "off"
        main.set_title(f"Front mask  {state}", loc="right", fontsize=9.4, pad=6,
                       color=hs.WINE if row["active"] else hs.SLATE)
        for ax, (line, dot, values, title) in zip(charts, markers):
            line.set_data(t[:i+1], values[:i+1])
            dot.set_data([t[i]], [values[i]])
            ax.set_title(f"{title}   {values[i]:.3f}", fontsize=8.2, pad=5)
        problems = hs.check_overlaps(fig)
        if problems:
            raise ValueError((i, problems))
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    save_gif(frames, docs / "figures" / "tut_breaking_anim.gif",
             fps=12.5, end_hold_ms=800, max_colors=96, dither=False, preserve_background=True)

    # Reuse the exact GIF states and drawing routine for the printed edition.
    stages = (0, np.flatnonzero(r["slope_flag"])[0],
              np.flatnonzero(r["rate_flag"])[0], len(t) - 1)
    fig, axes = plt.subplots(2, 2, figsize=(hs.WIDTH, 3.64), layout="constrained",
                             sharex=True, sharey=True)
    for j, (ax, i) in enumerate(zip(axes.flat, stages)):
        row = r[i]
        beach_view(ax, row, compact=True)
        ax.set_title(rf"Time {t[i]:.2f} s     $B_x$ {row['Bx']:.2f}     "
                     rf"$\eta_t$/BCI {row['rate']/row['bci']:.2f}     $\gamma$ {row['gamma']:.2f}",
                     fontsize=7.65, pad=4)
        if j % 2 == 0:
            ax.set_ylabel("Height  (m)", fontsize=8.1)
        if j >= 2:
            ax.set_xlabel("Distance  (m)", fontsize=8.1)
    breaking_figure(fig, "tut_breaking_anim",
                    "Four frames from the shoaling animation. A circle marks the crest "
                    "and a square marks the steepest face. Wine marks active front cells "
                    "as the wave steepens and its rate limit falls.")


def main():
    tut_shoaling_schematic()
    tut_shoaling_capillary()
    tut_shoaling_anim()
    tut_regime_surfaces()
    tut_regime_anim()
    tut_solver_symmetries()
    tut_solver_anim()
    tut_precision_ladder()
    tut_precision_anim()
    record = np.genfromtxt(docs / "data/tut_breaking.csv", delimiter=",", names=True, skip_header=1)
    tut_breaking(record)
    tut_breaking_criteria(record)
    tut_breaking_anim(record)
    print("Generated 7 static illustrations and 5 synchronized GIF/SVG animations for WaterWaveBase tutorials.")


if __name__ == "__main__":
    main()
