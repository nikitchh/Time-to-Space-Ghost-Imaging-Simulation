import matplotlib.pyplot as plt
import numpy as np
import scipy.constants as sc
from matplotlib.ticker import AutoMinorLocator
from scipy.linalg import sqrtm


# Spatial and temporal grids.
J = 600

t = np.linspace(-6e-12, 6e-12, J)
x = np.linspace(-3e-3, 3e-3, J)

# Frequency of the Thz pulse
Obj_freq = 2 * np.pi * 1e12


def Ed(t, x, T0=50e-15, w0=4e-3, psi=45, E_m=1):
    """Return the tilted Gaussian pulse field."""
    return E_m * np.exp(
        -((-1 / np.cos(np.pi * psi / 180)) ** 2 * x**2)
        / (4 * w0**2)
        - (
            t - (x * np.tan(np.pi * psi / 180)) / sc.speed_of_light
        ) ** 2
        / (4 * T0**2)
    )


def Thz_Field(t, Amp=1, TAU=1e-12, F=Obj_freq):
    """Return the sinusoidal THz field with a Gaussian envelope."""
    return Amp * np.exp(-(t**2) / (2 * TAU**2)) * np.sin(F * t)


# Temporal modulator.
PHI0 = np.pi / 2  # Initial modulator phase.
Dwg = 1e-3  # Waveguide size, m.

Vt = Dwg * Thz_Field(t)
Vpi = 2 * np.max(np.abs(Vt))

# Intensity transmittance of the modulator.
M = (1 + np.cos((np.pi * Vt) / Vpi - PHI0)) / 2
M = M[:, None]


def GI_evaluation(
    tt=t,
    xx=x,
    j=J,
    K=1000,
    Psi=45,
    T_0=50e-15,
    w_0=4e-3,
    Si=35e-6,
    mod=M,
    seed=42
):
    """Calculate the ghost image and its linear signal-to-noise ratio."""
    # Spatial and temporal mesh.
    T, X = np.meshgrid(tt, xx)

    # Pulse intensity envelope.
    P = abs(Ed(T, X, T0=T_0, w0=w_0, psi=Psi)) ** 2

    a = P.sum(axis=1)
    b = P @ mod

    # Independent Gaussian random vectors: zero mean and unit variance.
    rng = np.random.default_rng(seed)
    R_l = rng.standard_normal((j, K))

    # Spatial correlation matrix.
    C = np.zeros_like(P)
    C = np.exp(
        -((xx[None, :] - xx[:, None]) ** 2) / (2 * Si**2)
    )

    # Eigendecomposition of the correlation matrix.
    D, O = np.linalg.eig(C)

    nu_l = np.zeros_like(R_l)
    nu_l = O @ sqrtm(np.diag(D)) @ R_l

    # Intensity patterns.
    h = np.abs(nu_l.T) ** 2

    # Reference signals and bucket signals.
    n_l = h * P.sum(axis=1)[None, :]
    N_l = h @ (P @ mod)

    # Simulated ghost image.
    
    F_sim = np.sum(
        (n_l - n_l.mean(axis=0)) * N_l,
        axis=0,
    ) / (K - 1)
    # Normilized image.
    F_sim = F_sim / np.max(F_sim)
    
    # Temporal coordinates of the reconstructed image.
    t_img = xx * np.tan(np.deg2rad(Psi)) / sc.speed_of_light

    # Select the temporal region of the original object.
    mask = (t_img >= tt.min()) & (t_img <= tt.max())

    # Interpolate the object onto the image grid.
    mod_interp = np.interp(t_img[mask], tt, mod.ravel())

    # Peak signal-to-noise ratio.
    MSE = np.mean(np.abs(F_sim[mask] - mod_interp)**2)
    psnr = 10 * np.log10(1 / MSE)

    return F_sim, psnr


# Reconstruct images for two pulse durations and two ensemble sizes.
F_ghost_1k, PSNR1k = GI_evaluation(K=1000, T_0=50e-15, seed=1)
F_ghost_1k_250, PSNR1k250 = GI_evaluation(K=1000, T_0=250e-15, seed=2)

F_ghost_15k, PSNR15k = GI_evaluation(K=15000, T_0=50e-15, seed=3)
F_ghost_15k_250, PSNR15k250 = GI_evaluation(K=15000, T_0=250e-15, seed=4)

# Object and image time coordinates, ps.
t_object = t * 1e12
t_image = x / sc.speed_of_light * 1e12

# Save reconstructed images to a CSV file.
data = np.column_stack(
    (
        t_image,
        F_ghost_1k,
        F_ghost_1k_250,
        F_ghost_15k,
        F_ghost_15k_250,
    )
)

np.savetxt(
    "results.csv",
    data,
    delimiter=",",
    header=(
        "time_ps, Ghost_image_1k_fr_50fs, Ghost_image_1k_fr_250fs, "
        "Ghost_image_15k_fr_50fs, Ghost_image_15k_fr_250fs"
    ),
    comments="",
    fmt="%.18e",
)

# Plot the THz field, temporal object, and reconstructed images.
with plt.rc_context(
    {
        "font.family": "serif",
        "font.size": 13,
        "mathtext.fontset": "stix",
        "axes.linewidth": 1.5,
    }
):
    fig, (ax1, ax2, ax3, ax4) = plt.subplots(
        4,
        1,
        figsize=(7, 7),
        sharex=True,
        gridspec_kw={
            "height_ratios": [1.2, 1.2, 1.7, 1.7],
            "hspace": 0.08,
        },
    )

    # THz field.
    ax1.plot(
        t_object,
        Thz_Field(t) / np.max(Thz_Field(t)),
        color="#222222",
        linewidth=1.8,
    )
    ax1.set_ylim(-1.15, 1.15)
    ax1.set_yticks([-1, 0, 1])
    ax1.set_ylabel(
        "Normalized \n electric field",
        fontsize=13,
        multialignment="center",
        labelpad=10,
    )

    # Temporal object.
    ax2.plot(
        t_object,
        M,
        color="#4355a5",
        linewidth=1.8,
    )
    ax2.set_ylim(-0.05, 1.1)
    ax2.set_yticks([0, 0.5, 1])
    ax2.set_ylabel(
        "Intensity \n transmittance",
        fontsize=13,
        multialignment="center",
        labelpad=10,
    )

    # Reconstructed images for a 50 fs pulse.
    ax3.plot(
        t_image,
        F_ghost_1k,
        color="#e32f27",
        linewidth=1.5,
        linestyle="--",
    )
    ax3.plot(
        t_image,
        F_ghost_15k,
        color="forestgreen",
        linewidth=1.5,
    )
    ax3.set_xlim(t_object.min(), t_object.max())
    ax3.set_xticks(np.arange(-6, 7, 2))

    # Reconstructed images for a 250 fs pulse.
    ax4.plot(
        t_image,
        F_ghost_1k_250,
        color="#e32f27",
        linewidth=1.5,
        linestyle="--",
    )
    ax4.plot(
        t_image,
        F_ghost_15k_250,
        color="forestgreen",
        linewidth=1.5,
    )
    ax4.set_xlabel(r"Time $t$ (ps)")
    ax4.set_xlim(t_object.min(), t_object.max())
    ax4.set_xticks(np.arange(-6, 7, 2))

    # Common axis styling.
    for ax in (ax1, ax2, ax3, ax4):
        ax.grid(False)

        ax.tick_params(
            axis="both",
            which="major",
            direction="in",
            top=True,
            right=True,
            length=6,
            width=1.5,
            pad=7,
        )
        ax.tick_params(
            axis="both",
            which="minor",
            direction="in",
            top=True,
            right=True,
            length=3,
            width=1.2,
        )

        ax.xaxis.set_minor_locator(AutoMinorLocator(4))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    ax1.tick_params(axis="x", labelbottom=False)
    ax2.tick_params(axis="x", labelbottom=False)

    # Panel labels and pulse durations.
    for ax, label in zip(
        (ax1, ax2, ax3, ax4),
        (
            "(a)",
            "(b)",
            r"$T_0 = 50\,\mathrm{fs}\,\,\,\,\,$" + "(c)",
            r"$T_0 = 250\,\mathrm{fs}\,\,\,\,\,$" + "(d)",
        ),
    ):
        ax.text(
            0.97,
            0.93,
            label,
            transform=ax.transAxes,
            ha="right",
            va="top",
        )

    # SNR annotations.
    labels = {
        ax3: [
            (0.20, 0.93, f"PSNR={round(PSNR1k)} dB", "#e32f27"),
            (0.20, 0.82, f"PSNR={round(PSNR15k)} dB", "forestgreen"),
        ],
        ax4: [
            (0.20, 0.93, f"PSNR={round(PSNR1k250)} dB", "#e32f27"),
            (0.20, 0.82, f"PSNR={round(PSNR15k250)} dB", "forestgreen"),
        ],
    }

    for ax, texts in labels.items():
        for x, y, label, color in texts:
            ax.text(
                x,
                y,
                label,
                transform=ax.transAxes,
                ha="right",
                va="top",
                color=color,
                fontsize=10,
            )

    # Shared label for the reconstructed images.
    fig.text(
        0.06,
        0.33,
        "Normalized intensity",
        ha="center",
        va="center",
        rotation=90,
        fontsize=13,
    )
    fig.align_ylabels((ax1, ax2, ax3, ax4))
    fig.subplots_adjust(
        left=0.16,
        right=0.97,
        bottom=0.10,
        top=0.97,
    )

    plt.show()
