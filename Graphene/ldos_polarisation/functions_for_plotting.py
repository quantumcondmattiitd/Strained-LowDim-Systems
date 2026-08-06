'''
Visualize the local density of states (LDOS) for a finite graphene
nanostrip.

The LDOS is interpolated onto a regular grid and displayed as a heat map.
The plotting routine automatically adjusts the orientation and aspect ratio
for armchair and zigzag geometries. The figure is annotated with the
simulation parameters, energy splitting, and the calculated Majorana
polarization in the upper, lower, left, and right halves of the strip.

The disorder could be plotted using plot_disorder() function

'''

# Required modules
from scipy.stats import truncnorm # type: ignore
from matplotlib import pyplot as plt # type: ignore
from scipy.interpolate import griddata # type: ignore
from matplotlib.colors import LinearSegmentedColormap # type: ignore
import numpy as np # type: ignore


def plot_ldos(xs, ys, density_values, Bx, By, Bz, mu, strain,
              band_gap, mode_splitting, direction,
              up, down, left, right, strip):

    # ----- interpolation -----
    Nx, Ny = 300, 120
    xg = np.linspace(xs.min(), xs.max(), Nx)
    yg = np.linspace(ys.min(), ys.max(), Ny)
    X, Y = np.meshgrid(xg, yg)

    density = griddata(
        np.column_stack((xs, ys)),
        density_values,
        (X, Y),
        method="cubic",
        fill_value=0,
    )

    density = np.clip(density, 0, None)
    if density.max() > 0:
        density /= density.max()

    # ----- Strip-specific settings -----
    if strip == "armchair":
        density_plot = density
        figsize = (12, 1.5)
        aspect = "auto"
        extent = [xg[0], xg[-1], yg[0], yg[-1]]
        cmap_max = (15, 0, 0)
        text_y = 1.15
        vmax = density.max()

    elif strip == "zigzag":
        density_plot = density.T
        figsize = (10, 3)
        aspect = "equal"
        extent = [yg[0], yg[-1], xg[0], xg[-1]]
        cmap_max = (10, 0, 0)
        text_y = 1.02
        vmax = 1

    black_red = LinearSegmentedColormap.from_list(
        "black_red",
        [(0, 0, 0), cmap_max],
        N=256,
    )

    fig, ax = plt.subplots(figsize=figsize)

    ax.imshow(
        density_plot,
        origin="lower",
        aspect=aspect,
        extent=extent,
        cmap=black_red,
        vmin=0,
        vmax=vmax,
    )

    ax.set_facecolor("black")
    ax.axis("off")

    # ----- Annotation -----
    fields = {"x": Bx, "y": By, "z": Bz}
    key = next((k for k, v in fields.items() if abs(v) > 1e-12), None)
    B_string = rf"B_{key}/t = {fields[key]:.3f}" if key else r"B/t = 0"

    text = (
        rf"$\mu/t = {mu:.3f} \quad "
        rf"{B_string} \quad "
        rf"Str = {strain} \quad "
        rf"\delta E = {band_gap:.6f}$"
        "\n"
        rf"$E = {mode_splitting:.4f} \quad "
        rf"direction = {direction} \quad "
        rf"|P_u| = {up:.3f} \quad "
        rf"|P_d| = {down:.3f} \quad "
        rf"|P_l| = {left:.3f} \quad "
        rf"|P_r| = {right:.3f}$"
    )

    ax.text(
        0.5,
        text_y,
        text,
        transform=ax.transAxes,
        ha="center",
        va="bottom",
        fontsize=10 if strip == "armchair" else 11,
        color="black",
    )

    plt.tight_layout()
    plt.show()


def plot_disorder(disorder, seed_dis, strip):
    x = disorder[:, 0]
    y = disorder[:, 1]
    V = disorder[:, 2]

    if strip == "armchair":
        scale_factor = 1
        x_vis = x

        fig, ax = plt.subplots(figsize=(10, 1.2), dpi=100)
        vmax = np.max(np.abs(V))
        cont = ax.tricontourf(
            x_vis, y, V,
            levels=200,
            cmap="hot",
            vmin=-vmax,
            vmax=vmax
        )


        # ---- Seed label ----
        ax.text(
            0.5, 1.15,
            rf"$seed = {seed_dis}$",
            transform=ax.transAxes,
            ha="center",
            va="bottom",
            fontsize=12
        )

        ax.set_aspect('auto')
        ax.axis("off")

        plt.tight_layout()
        plt.show()

    if strip == "zigzag":
        Nx, Ny = 200, 600   # resolution (increase for smoother)

        xi = np.linspace(np.min(x), np.max(x), Nx)
        yi = np.linspace(np.min(y), np.max(y), Ny)

        Xi, Yi = np.meshgrid(xi, yi)

        # Interpolate disorder onto grid
        Vi = griddata((x, y), V, (Xi, Yi), method='cubic')

        # Fill NaNs (important for edges)
        Vi = np.nan_to_num(Vi, nan=0.0)

       
        # --- rotate by 90 degrees ---
        fig, ax = plt.subplots(figsize=(10, 1.2), dpi=120)

        vmax = np.max(np.abs(V))

        im = ax.imshow(
            Vi.T,   # transpose rotates the field
            extent=[y.min(), y.max(), x.min(), x.max()],  # swap axes
            origin='lower',
            cmap='hot',
            vmin=-vmax,
            vmax=vmax,
            aspect='auto'
        )


        ax.set_xticks([])
        ax.set_yticks([])

        plt.tight_layout()
        plt.show()
