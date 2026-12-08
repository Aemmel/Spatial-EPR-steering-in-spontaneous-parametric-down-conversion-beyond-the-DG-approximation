# %%
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import matplotlib as mpl
from scipy.stats import linregress
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))

plt.style.use(r'./paper.mplstyle')

def load_data(name, **kwargs):
    return np.loadtxt('data/' + name + '.csv', delimiter=',', **kwargs).transpose()

def cm2in(x, y):
    return (x/2.54, y/2.54)

def add_hline(ax, y):
    y_lim = ax.get_ylim()
    x_lim = ax.get_xlim()

    ax.axhline(y, c = 'k', lw = 1, ls = '--', zorder = 1.9) # standard zorder for plots is at z=2, so z=1.9 ensures its always drawn behind the plots
    
    ax.set_xlim(x_lim)
    ax.set_ylim(y_lim)

LINEWIDTH_FULL = 16.3 # \linewidth for figure*
LINEWIDTH_HALF = 8.6  # \linewidth for figure

# %%
# ================================================
#                Steering criteria
# ================================================
fig, ax = plt.subplots(figsize=cm2in(LINEWIDTH_FULL, 8))

data = load_data("EPR_criteria_bsigma=0.01-2.5")

ax.plot(data[0], data[1], label=r'ORC for sinc')
ax.plot(data[0], data[2], label=r'ORC for DG')
ax.plot(data[0], data[3], label=r'LRC for DG')
ax.plot(data[0], data[4], label=r'EC for sinc')

add_hline(ax, 1)

ax.set_xlabel(r'$ b / w_\mathrm{p}$')
ax.set_ylabel('normalized steering criterion')

ax.set_ylim(0, 2.05)
ax.set_xlim(0, 2.5)

ax.legend()

ax.tick_params(axis="x", pad=5)
ax.tick_params(axis="y", pad=3)

fig.savefig(
    "../Document/figs/Comparison_criteria.pdf",
    bbox_inches="tight"
)

plt.show()

# %%
# ================================================
#                Schmidt number
# ================================================
fig, ax = plt.subplots(figsize=cm2in(LINEWIDTH_HALF, 6))

data = load_data('schmidt_numbers')

def SchmidtKDG(bwp):
    alpha = 0.72
    return 1/4 * (2 * np.sqrt(alpha) * bwp + 1 / (2 * np.sqrt(alpha) * bwp))**2
vSchmidtKDG = np.vectorize(SchmidtKDG)

ax.plot(data[0], data[1], label='$K$ for sinc')
ax.plot(data[0], vSchmidtKDG(data[0]), label='$K$ for DG')

ax.legend()

ax.set_xlabel(r'$ b / w_\mathrm{p}$')
ax.set_ylabel(r'$K$')

ax.set_ylim(0, ax.get_ylim()[1])
add_hline(ax, 1)

fig.savefig('../Document/figs/Schmidt_number.pdf', bbox_inches="tight")

plt.show()

# %%
# ================================================
#                Different alpha
# ================================================
fig, ax = plt.subplots(figsize=cm2in(LINEWIDTH_HALF, 7))

data = load_data('DG_different_alpha')

ax.plot(data[0], data[1], color='C0', ls='-.', label=r'$\alpha=0.304$')
ax.plot(data[0], data[2], color='C0', )
ax.plot(data[0], data[3], color='C1', ls='-.', label=r'$\alpha=0.72$')
ax.plot(data[0], data[4], color='C1', )
ax.plot(data[0], data[5], color='C2', ls='-.', label=r'$\alpha=1.0$')
ax.plot(data[0], data[6], color='C2', )
ax.plot(data[0], data[7], color='C3', ls='-.', label=r'$\alpha=1.264$')
ax.plot(data[0], data[8], color='C3', )

add_hline(ax, 1)

ax.set_xlabel(r'$ b / w_\mathrm{p}$')
ax.set_ylabel('normalized steering criterion')

ax.legend()

ax.set_ylim(0, 2.05)
ax.set_xlim(0, 2.5)

ax.tick_params(axis="x", pad=5)
ax.tick_params(axis="y", pad=3)

fig.savefig('../Document/figs/DG_different_alpha.pdf', bbox_inches="tight")

plt.show()

# %%
# ================================================
#                Parity assisted steering criterion
# ================================================
fig, ax = plt.subplots(figsize=cm2in(LINEWIDTH_HALF, 7.2))

data = load_data("sign_correlations")

sr = 1+data[1]**2
sp = 1+data[2]**2

minbwp_at = np.argmin(np.abs(sr - sp))

combined = np.concatenate([sp[:minbwp_at], sr[minbwp_at:]])

ax.plot(data[0], sr, label=r"$E_\Pi^2+E_r^2$", ls='--')
ax.plot(data[0], sp, label=r"$E_\Pi^2+E_p^2$", ls=":")
ax.plot(data[0], combined, label=r"$\mathcal{S}$")

add_hline(ax, 1)

ax.set_xlabel(r"$ b / w_\mathrm{p}$")
ax.set_ylabel(r"$\mathcal{S}$")

ax.set_ylim(0.85, 1.75)
ax.set_xlim(0, 2.55)

ax.legend()

ax.tick_params(axis="x", pad=5)
ax.tick_params(axis="y", pad=3)

fig.savefig("../Document/figs/Parity-assisted_criterion.pdf", bbox_inches="tight")

plt.show()


# %%

print("You've reached the bottom. Congrats!")
