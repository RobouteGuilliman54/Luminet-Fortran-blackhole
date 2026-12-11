import argparse
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

B_crit = 3.0 * np.sqrt(3.0)
Keys = ("xmin", "xmax", "ymin", "ymax", "theta", "r_in", "r_out", "fmax")


# Input:
def read_main(path):
    """Read the raw binary file written by main.f90."""
    with open(path, "rb") as f:
        magic, nx, ny, nmax = np.fromfile(f, "<i4", 4)
        if magic != 1979:
            raise SystemExit("Bad output file")
        d = dict(zip(Keys, np.fromfile(f, "<f8", 8)))
        n = int(nx) * int(ny)
        for name, dtype in (("flux", "<f4"), ("rvis", "<f4"), ("order", "<i4"), ("r0", "<f4"), ("r1", "<f4")):
            a = np.fromfile(f, dtype, n)
            if a.size != n:
                raise SystemExit("%s is truncated" % path)
            d[name] = a.reshape(int(ny), int(nx))
        d["nx"], d["ny"], d["nmax"] = int(nx), int(ny), int(nmax)
    return d


def block_mean(a, f):
    """Average f x f blocks of pixels."""
    if f <= 1:
        return a
    ny, nx = (a.shape[0] // f) * f, (a.shape[1] // f) * f
    return a[:ny, :nx].reshape(ny // f, f, nx // f, f).mean(axis=(1, 3))


def tonemap(flux, vmax, gamma):
    """Observed flux in units of F_Smax."""
    return np.clip(flux / vmax, 0.0, 1.0) ** gamma


def pixel_centres(d):
    x = d["xmin"] + (np.arange(d["nx"]) + 0.5) * (d["xmax"] - d["xmin"]) / d["nx"]
    y = d["ymin"] + (np.arange(d["ny"]) + 0.5) * (d["ymax"] - d["ymin"]) / d["ny"]
    return np.meshgrid(x, y)


# Image:
def stipple_points(d, a):
    """Random dot positions: the density of dots follows the observed flux."""
    nx, ny = d["nx"], d["ny"]
    w = tonemap(d["flux"], a.vmax, a.dot_gamma).ravel().astype(np.float64)
    cdf = np.cumsum(w)
    cdf /= cdf[-1]
    rng = np.random.default_rng(a.seed)
    idx = np.searchsorted(cdf, rng.random(a.dots))  # pixel chosen with probability - brightness
    iy, ix = np.divmod(np.minimum(idx, nx * ny - 1), nx)
    dx, dy = (d["xmax"] - d["xmin"]) / nx, (d["ymax"] - d["ymin"]) / ny
    x = d["xmin"] + (ix + rng.random(a.dots)) * dx  # jitter the dot inside its pixel
    y = d["ymin"] + (iy + rng.random(a.dots)) * dy
    return x, y


def stipple(d, a):
    """White dots on black, as in the hand-inked Fig. 11 of the original paper."""
    x, y = stipple_points(d, a)
    width_in = 10.0
    fig = plt.figure(figsize=(width_in, width_in * (d["ymax"] - d["ymin"]) / (d["xmax"] - d["xmin"])), facecolor="k")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_facecolor("k")
    ax.scatter(x, y, s=a.dot_size, c="w", marker="o", linewidths=0)
    ax.set_xlim(d["xmin"], d["xmax"])
    ax.set_ylim(d["ymin"], d["ymax"])
    ax.axis("off")
    if a.frame:  # the thin inset frame of the original picture
        m = 0.012 * (d["xmax"] - d["xmin"])
        ax.add_patch(Rectangle((d["xmin"] + m, d["ymin"] + m), (d["xmax"] - d["xmin"]) - 2 * m,
                               (d["ymax"] - d["ymin"]) - 2 * m, fill=False, edgecolor="w", linewidth=0.6))
    out = a.prefix + "_stipple.png"
    fig.savefig(out, dpi=a.dpi, facecolor="k")
    plt.close(fig)
    print("wrote", out, "(%d dots)" % a.dots)


def figures(d, a):
    """Analogues of Figs. 5-11 of the paper: isoradials, lines of constant redshift, lines of constant flux."""
    X, Y = pixel_centres(d)
    th = np.radians(d["theta"])
    r0 = np.where(d["r0"] > 0, d["r0"], np.nan).astype(float)
    r1 = np.where(d["r1"] > 0, d["r1"], np.nan).astype(float)
    ext = [d["xmin"], d["xmax"], d["ymin"], d["ymax"]]
    fig, axs = plt.subplots(2, 2, figsize=(15, 15 * (d["ymax"] - d["ymin"]) / (d["xmax"] - d["xmin"]) * 1.12))
    elev = 90.0 - d["theta"]

    def decorate(ax, title):
        ax.add_patch(Circle((0, 0), B_crit, fill=False, hatch="//////", edgecolor="0.55", linewidth=0.6))
        ax.set_xlim(d["xmin"], d["xmax"])
        ax.set_ylim(d["ymin"], d["ymax"])
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("x  [M]")
        ax.set_ylabel("y  [M]")

    # (a) isoradial curves, Figs. 5-6: full = direct image, dashed = secondary image
    ax = axs[0, 0]
    ax.contour(X, Y, r0, levels=[6, 10, 20, 30], colors="k", linewidths=0.9)
    ax.contour(X, Y, r1, levels=[6, 10, 20, 30], colors="k", linewidths=0.8, linestyles="--")
    decorate(ax, "isoradial curves r = 6, 10, 20, 30 M (full: direct, dashed: secondary image)")

    # (b) lines of constant redshift of the direct image, Figs. 7-8
    ax = axs[0, 1]
    ok = np.isfinite(r0) & (r0 > d["r_in"]) & (r0 < d["r_out"])
    rr = np.where(ok, r0, 10.0)
    z = np.where(ok, (1 + X * np.sin(th) / rr**1.5) / np.sqrt(1 - 3 / rr) - 1, np.nan)
    cs = ax.contour(X, Y, z, levels=[-0.15, -0.10, -0.05, 0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.50, 0.75],
                    colors="k", linewidths=0.8)
    ax.clabel(cs, fmt="%.2f", fontsize=6)
    ax.contour(X, Y, r0, levels=[d["r_in"]], colors="k", linestyles="--", linewidths=0.8)
    decorate(ax, "lines of constant redshift z (direct image)")

    # (c) lines of constant observed flux of the direct image, Figs. 9-10
    ax = axs[1, 0]
    fdir = np.ma.masked_where(d["order"] != 0, d["flux"])
    cs = ax.contour(X, Y, fdir, levels=[0.05, 0.10, 0.15, 0.20, 0.30, 0.60, 0.90, 1.20, 1.50, 1.80, 2.10, 2.50],
                    colors="k", linewidths=0.8)
    ax.clabel(cs, fmt="%.2f", fontsize=6)
    ax.contour(X, Y, r0, levels=[d["r_in"]], colors="k", linestyles="--", linewidths=0.8)
    decorate(ax, "lines of constant flux F / F_Smax (direct image)")

    # (d) the picture itself, Fig. 11
    ax = axs[1, 1]
    xs, ys = stipple_points(d, a)
    ax.set_facecolor("k")
    ax.scatter(xs, ys, s=0.4 * a.dot_size, c="w", marker="o", linewidths=0)
    ax.set_xlim(d["xmin"], d["xmax"])
    ax.set_ylim(d["ymin"], d["ymax"])
    ax.set_title("simulated photograph", fontsize=10)
    ax.set_xlabel("x  [M]")
    ax.set_ylabel("y  [M]")

    fig.suptitle("Schwarzschild black hole with thin accretion disk, observer %.0f deg above the disk plane "
                 "(after Luminet 1979)" % elev, fontsize=12)
    fig.tight_layout()
    out = a.prefix + "_figures.png"
    fig.savefig(out, dpi=110)
    plt.close(fig)
    print("wrote", out)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binfile", help="file written by main.f90")
    p.add_argument("--style", choices=("all", "stipple", "figures"), default="all")
    p.add_argument("--prefix", default="blackhole", help="output file name prefix")
    p.add_argument("--vmax", type=float, default=2.6, help="flux (in units of F_Smax) that maps to white")
    p.add_argument("--gamma", type=float, default=0.8, help="tone curve exponent (1 = linear)")
    p.add_argument("--dots", type=int, default=120000, help="number of dots in the stipple picture")
    p.add_argument("--dot-size", type=float, default=0.45, help="dot area in points^2")
    p.add_argument("--dot-gamma", type=float, default=1.0, help="dot density ~ (flux/vmax)^dot_gamma")
    p.add_argument("--dpi", type=int, default=200, help="resolution of the stipple picture")
    p.add_argument("--no-frame", dest="frame", action="store_false", help="no inset frame in the stipple picture")
    p.add_argument("--seed", type=int, default=1979, help="random seed of the stipple picture")
    a = p.parse_args()

    d = read_main(a.binfile)
    print("%s: %d x %d pixels, observer at theta0 = %.1f deg, disk %.0f - %.0f M, F_Smax = %.4e" %
          (a.binfile, d["nx"], d["ny"], d["theta"], d["r_in"], d["r_out"], d["fmax"]))
    print("peak flux in the picture: %.3f F_Smax" % d["flux"].max())

    if a.style in ("all", "stipple"):
        stipple(d, a)
    if a.style in ("all", "figures"):
        figures(d, a)


if __name__ == "__main__":
    main()
