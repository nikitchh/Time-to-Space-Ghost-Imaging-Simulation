import numpy as np
from scipy.linalg import sqrtm
import scipy.constants as sc
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator

# time and space region
J = 300 # number of pixels
K = 10000 # number of frames (realisations of modulator patterns)
N2 = 1000 # less number of frames for comparison
t = np.linspace(-6e-12, 6e-12, J)
x = np.linspace(-3e-3, 3e-3, J)
T,X = np.meshgrid(t,x)

Psi = 45 # angle of grating rotation
T_0 = 50e-15 # initial pulse duration
w_0 = 4e-3 # transverse beam width

Ed_max = 1 # tilted pulse field amplitude
Si = 35e-6 # coherence lenght

# Parameters of the temporal object (Thz pulse with std = 1ps)
Tau_obj = 1e-12 # std
Amp_obj = 1 # amplitude
Freq_obj = 2 * np.pi * 1e9 # frequency
PHI0 = np.pi/2 # initial phaze of the modulator
Dwg = 1e-3 # size of the waveguide

def Ed(t, x, T0 = T_0, w0 = w_0, psi = Psi, E_m = Ed_max):
    return(Ed_max * np.exp(-((-1/np.cos(np.pi * psi / 180))**2 * x**2)/(4 * w0**2) - ((t - (x * np.tan(np.pi * psi / 180)) / sc.speed_of_light)**2)/(4 * T0**2)))

def Thz_Field(T, A, TAU, F):
    return A * np.exp(-(T**2)/(2*TAU**2)) * np.sin(F * T)

Vt = Dwg * Thz_Field(t, Amp_obj, Tau_obj, Freq_obj)
Vpi = 2 * np.max(np.abs(Vt))

# modulator response
M = (1 + np.cos((np.pi * Vt)/ Vpi - PHI0))/2
M = M[:, None]

# dioganal matrices (pulse duration 50fs and 250fs)
P_50 = abs(Ed(T,X))**2
P_500 = abs(Ed(T,X,250e-15))**2

# random vectors R_l
rng = np.random.default_rng()

R_l = np.zeros((J, K))
# behind -- mean = 0, dispersion = 1
R_l = rng.standard_normal((J, K))

# matrix C
C = np.zeros_like(P_50)
C = np.exp(-((x[None, :] - x[:, None])**2)/(2*Si**2))

# matrix decomposition of С
D, O = np.linalg.eig(C)

nu_l = np.zeros_like(R_l)
nu_l = O @ sqrtm(np.diag(D)) @ R_l

# creating diagonal matrices H
H = np.abs(nu_l.T[:, :, None])**2 * np.eye(J)

def GI_evaluation(Mod, Field, Obj, N):
    # ghost image
    h = np.diagonal(Mod, axis1=1, axis2=2)  # (K, J)

    n_l = h * Field.sum(axis=1)[None, :]
    N_l = h @ (Field @ Obj)

    def F_ghost(n, b):
        return np.mean(
            (n - n.mean(axis=0)) * (b - b.mean(axis=0)),
            axis=0
        )

    return F_ghost(n_l[:N], N_l[:N]), F_ghost(n_l, N_l)

F_ghost_1k, F_ghost_10k = GI_evaluation(H, P_50, M, N2)
F_ghost_1k_250, F_ghost_10k_250 = GI_evaluation(H, P_500, M, N2)

F_ghost_1k = F_ghost_1k/np.max(F_ghost_1k)
F_ghost_10k = F_ghost_10k/np.max(F_ghost_10k)

F_ghost_1k_250 = F_ghost_1k_250/np.max(F_ghost_1k_250)
F_ghost_10k_250 = F_ghost_10k_250/np.max(F_ghost_10k_250)

# temporal axis of the object (to remove 1E-12 on the picture), ps
t_object = t * 1e12
t_image = x / sc.speed_of_light * 1e12

with plt.rc_context({
    "font.family": "serif",
    "font.size": 13,
    "mathtext.fontset": "stix",
    "axes.linewidth": 1.5,
}):
    fig, (ax1, ax2, ax3, ax4) = plt.subplots(
        4, 1,
        figsize=(7, 7),
        sharex=True,
        gridspec_kw={
            "height_ratios": [1.2, 1.2, 1.5, 1.5],
            "hspace": 0.08,
        },
    )

    # Thz field
    ax1.plot(
        t_object, Thz_Field(t, Amp_obj, Tau_obj, Freq_obj)/np.max(Thz_Field(t, Amp_obj, Tau_obj, Freq_obj)),
        color="#222222",
        linewidth=1.8,
    )
    ax1.set_ylim(-1.15, 1.15)
    ax1.set_yticks([-1, 0, 1])
    ax1.set_ylabel(
    "Normalized\nelectric field",
    fontsize=13,
    multialignment="center",
    labelpad=10
    )

    # temporal object
    ax2.plot(
        t_object, M,
        color="#4355a5",
        linewidth=1.8,
    )
    ax2.set_ylim(-0.05, 1.1)
    ax2.set_yticks([0, 0.5, 1])
    ax2.set_ylabel(
    "Intensity \n transmittance",
    fontsize=13,
    multialignment="center",
    labelpad=10
    )

    # reconstructed image
    ax3.plot(
        t_image, F_ghost_1k,
        color="#e32f27",
        linewidth=1.5,
        linestyle='--',
    )
    ax3.plot(
        t_image, F_ghost_10k,
        color="forestgreen",
        linewidth=1.5,
    )   

    ax3.set_xlim(t_object.min(), t_object.max())
    ax3.set_xticks(np.arange(-6, 7, 2))

    ax4.plot(
        t_image, F_ghost_1k_250,
        color="#e32f27",
        linewidth=1.5,
        linestyle='--',
    )
    ax4.plot(
        t_image, F_ghost_10k_250,
        color="forestgreen",
        linewidth=1.5,
    )
    ax4.set_xlabel(r"Time $t$, ps")
    ax4.set_xlim(t_object.min(), t_object.max())
    ax4.set_xticks(np.arange(-6, 7, 2))
    # style
    for ax in (ax1, ax2, ax3, ax4):
        ax.grid(False)

        ax.tick_params(
            axis="both", which="major",
            direction="in",
            top=True, right=True,
            length=6, width=1.5,
            pad=7,
        )
        ax.tick_params(
            axis="both", which="minor",
            direction="in",
            top=True, right=True,
            length=3, width=1.2,
        )

        ax.xaxis.set_minor_locator(AutoMinorLocator(4))
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))

    ax1.tick_params(axis="x", labelbottom=False)
    ax2.tick_params(axis="x", labelbottom=False)

    for ax, label in zip(
        (ax1, ax2, ax3, ax4),
        ("(a)", "(b)", "(c)\n" + r"$T_0 = 50\,\mathrm{fs}$", "(d)\n" + r"$T_0 = 250\,\mathrm{fs}$"),
    ):
        ax.text(
            0.97, 0.90, label,
            transform=ax.transAxes,
            ha="right", va="top",
        )

    fig.text(
    0.06, 0.33,
    "Normalized intensity",
    ha="center",
    va="center",
    rotation=90,
    fontsize=13
    )
    fig.align_ylabels((ax1, ax2, ax3, ax4))
    fig.subplots_adjust(
        left=0.16, right=0.97,
        bottom=0.10, top=0.97,
    )

    plt.show()