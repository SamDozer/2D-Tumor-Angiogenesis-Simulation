"""Shared building blocks for the notebooks in corrected/notebooks/.

The notebooks import this file (it sits one folder above them), and the
tests in corrected/tests/ check it. Grid quantities are in grid units:
delta_x is the cell size and delta_t the time step.
"""
import numpy as np
import matplotlib.pyplot as plt


# ---------------------------------------------------------------- numerics

def laplacian(f, dx=1.0, bc="periodic"):
    """5-point (3-point in 1D) finite-difference Laplacian of a 1D or 2D array.

    bc="periodic": the grid wraps around, as in the original notebooks.
    bc="noflux":   zero-gradient edges, so nothing enters or leaves the grid.
    """
    if bc == "periodic":
        total = 0
        for axis in range(f.ndim):
            total = total + np.roll(f, 1, axis=axis) + np.roll(f, -1, axis=axis)
    elif bc == "noflux":
        g = np.pad(f, 1, mode="edge")          # ghost cells copy the edge value
        inner = tuple(slice(1, -1) for _ in range(f.ndim))
        total = 0
        for axis in range(f.ndim):
            up = list(inner); up[axis] = slice(2, None)
            down = list(inner); down[axis] = slice(None, -2)
            total = total + g[tuple(up)] + g[tuple(down)]
    else:
        raise ValueError(f"unknown boundary condition {bc!r}")
    return (total - 2 * f.ndim * f) / dx**2


def check_stability(D, dt, dx, ndim=2):
    """The explicit scheme is stable only if D*dt/dx^2 <= 1/(2*ndim)."""
    limit = 1 / (2 * ndim)
    if D * dt / dx**2 > limit:
        raise ValueError(f"unstable: D*dt/dx^2 = {D * dt / dx**2:.3g} > {limit:g}; reduce dt")


# ---------------------------------------------------------- initial states

def grid_indices(l):
    """Row and column index arrays for an l x l grid."""
    return np.meshgrid(np.arange(l), np.arange(l), indexing="ij")


def gaussian(i, j, ci, cj, A, sigma):
    return A * np.exp(-((i - ci)**2 + (j - cj)**2) / (2 * sigma**2))


def three_regions(l=200, A=0.05, sigmas=(15, 25, 12), cutoff=0.0, dx=1.0):
    """The three overlapping Gaussian tumour regions used in notebooks 2-6.

    `l` is the number of grid cells per side and `dx` their size, so the domain
    is l*dx wide. Positions and widths are in the same units as dx, which lets a
    finer grid (smaller dx, larger l) describe the same tumour.

    Densities below `cutoff` are set to zero: a Gaussian never reaches exactly
    zero, and with logistic growth its tiny tails would grow everywhere.
    """
    i, j = grid_indices(l)
    size = l
    if dx != 1.0:                      # physical coordinates on a refined grid
        i, j, size = i * dx, j * dx, l * dx
    s1, s2, s3 = sigmas
    n = gaussian(i, j, size/2, size/2 - 10, A, s1) + gaussian(i, j, size/2, 3*size/4 - 30, A, s2) \
        + gaussian(i, j, 2*size/5, 3*size/5 - 10, A, s3)
    if cutoff:
        n[n < cutoff] = 0.0
    return n


def beta_split(l, left, right):
    """Vessel growth rate beta: one value on the left half, another on the right."""
    beta = np.zeros((l, l))
    beta[:, : l // 2] = left
    beta[:, l // 2 :] = right
    return beta


# ------------------------------------------------------------ model steps

def fk_step(n, D, alpha, n_max, dt, dx=1.0, bc="periodic"):
    """One explicit step of the Fisher-Kolmogorov equation
    dn/dt = D lap(n) + alpha n (1 - n/n_max)."""
    return n + dt * (D * laplacian(n, dx, bc) + alpha * n * (1 - n / n_max))


def vessel_boost(V, gamma):
    """Growth boost from vessels, V^gamma - 1, as on the course's model slide
    (original/course-notes/08-model-equations-slide.pptx). It is 0 where no new
    vessels have formed (V = 1) and also for gamma = 0, i.e. non-functional
    irrigation; larger gamma means more functional vessels. V is clamped at 1,
    the initial vessel density, so the boost is never negative."""
    return np.maximum(V, 1.0) ** gamma - 1


def irrigation_step(n, V, beta, D, alpha0, alpha1, gamma, n_max, v_max, dt, dx=1.0, bc="periodic"):
    """One explicit step of the irrigation model from the course's model slide:
    dn/dt = D lap(n) + [alpha0 + alpha1 (V^gamma - 1)] n (1 - n/n_max)
    dV/dt = beta V n (1 - V/v_max)
    Both fields are updated from the previous step."""
    rate = alpha0 + alpha1 * vessel_boost(V, gamma)
    n_next = n + dt * (D * laplacian(n, dx, bc) + rate * n * (1 - n / n_max))
    V_next = V + dt * beta * n * V * (1 - V / v_max)
    return n_next, V_next


def nutrient_step(n, c, V, beta, D, alpha0, n_max, v_max, D_c, lam, s, dt, substeps, dx=1.0, bc="periodic"):
    """One step of the extension model (notebook 06): vessels supply a nutrient c
    that sets the carrying capacity n_max * c; hypoxic tumour cells grow vessels.
    The fast nutrient is advanced with `substeps` smaller steps."""
    dt_c = dt / substeps
    for _ in range(substeps):
        c = c + dt_c * (D_c * laplacian(c, dx, bc) + s * V * (1 - c) - lam * n * c)
    K = n_max * c
    n_next = n + dt * (D * laplacian(n, dx, bc) + alpha0 * n * (K - n) / n_max)
    V_next = V + dt * beta * n * (1 - c) * (1 - V / v_max)
    return n_next, c, V_next


def nutrient_equilibrium(V, supply_ratio, n_max=1.0):
    """Nutrient level c of the uniform steady state deep inside a tumour.

    With no gradients, dc/dt = 0 gives s V (1 - c) = lam n c, and dn/dt = 0 gives
    n = n_max c. With r = s/lam = supply_ratio this is
        n_max c^2 + r V c - r V = 0,
    whose positive root is returned; the tumour density there is n_max * c.
    It does not depend on the proliferation rate or the diffusion coefficients,
    only on vessel density, supply and carrying capacity."""
    rV = supply_ratio * np.asarray(V, dtype=float)
    return (-rV + np.sqrt(rV**2 + 4 * n_max * rV)) / (2 * n_max)


# Two equal patches, one in each half of the domain, as fractions of its width
# (on the 200-wide domain: rows 60-140, columns 20-80 and 120-180).
LEFT_PATCH = ((0.3, 0.7), (0.1, 0.4))
RIGHT_PATCH = ((0.3, 0.7), (0.6, 0.9))


def patch_mean(field, patch):
    """Mean of a square `field` over a patch given as fractions of the domain,
    so the same piece of tissue is measured on any grid."""
    l = field.shape[0]
    (y0, y1), (x0, x1) = patch
    return float(field[round(y0 * l):round(y1 * l), round(x0 * l):round(x1 * l)].mean())


def run_nutrient_model(beta_left=0.0, beta_right=0.5, *, size=200, dx=1.0, dt=0.1, t_end=100.0,
                       D=0.2, alpha0=1.0, n_max=1.0, v_max=4.0, D_c=40.0, L=8.0,
                       supply_ratio=0.1, substeps=20, cutoff=1e-3, bc="periodic", record_every=1.0):
    """Run the extension model (notebook 06) and return its key outputs.

    Nutrient consumption is lam = D_c / L^2, so L is how far nutrient reaches
    into a dense tumour, and the supply rate is s = supply_ratio * lam. Angiogenesis
    runs at beta_left on the left half and beta_right on the right half.
    `substeps` is raised automatically if the nutrient update would be unstable.

    Returns a dict with the final fields ("n", "c", "V"), the mean tumour density
    over time in the left and right patches ("t", "left", "right"), and the
    stable number of nutrient sub-steps actually used ("substeps").
    """
    l = int(round(size / dx))
    lam = D_c / L**2
    s = supply_ratio * lam
    check_stability(D, dt, dx)
    # Nutrient sub-steps. The explicit 2D update is stable when
    #   8 D_c dt_c / dx^2 + (s V + lam n) dt_c <= 2,
    # so require it to stay below 1.8 for a margin, and also keep D_c dt_c / dx^2
    # at most 0.2 on its own.
    k_max = s * v_max + lam * n_max
    needed = max(D_c * dt / (0.2 * dx**2), (8 * D_c / dx**2 + k_max) * dt / 1.8)
    substeps = max(substeps, int(np.ceil(needed)))

    n = three_regions(l, cutoff=cutoff, dx=dx)
    c = np.ones((l, l))
    V = np.ones((l, l))
    beta = beta_split(l, beta_left, beta_right)
    steps = int(round(t_end / dt))
    every = max(1, int(round(record_every / dt)))
    out = {"t": [], "left": [], "right": [], "substeps": substeps}
    for step in range(1, steps + 1):
        n, c, V = nutrient_step(n, c, V, beta, D, alpha0, n_max, v_max, D_c, lam, s,
                                dt, substeps, dx, bc)
        if step % every == 0 or step == steps:          # always record the end
            out["t"].append(step * dt)
            out["left"].append(patch_mean(n, LEFT_PATCH))
            out["right"].append(patch_mean(n, RIGHT_PATCH))
    out.update(n=n, c=c, V=V)
    return out


# ------------------------------------------------------------- analysis

def front_position(n, dx, level=0.5):
    """Position of a 1D front moving right: where n first drops below `level`,
    linearly interpolated between grid points."""
    k = int(np.argmax(n < level))
    if k == 0:
        return np.nan
    x0, x1 = (k - 1) * dx, k * dx
    return x0 + (n[k - 1] - level) / (n[k - 1] - n[k]) * (x1 - x0)


def continuum_speed(D, alpha):
    """Fisher-Kolmogorov front speed in the continuum limit: 2 sqrt(D alpha)."""
    return 2 * np.sqrt(D * alpha)


def lattice_speed(D, alpha, dx):
    """Front speed of the Fisher-Kolmogorov equation on a grid with spacing dx
    (continuous time): the minimum over lambda of
        [alpha + 2 D (cosh(lambda dx) - 1) / dx^2] / lambda.
    It tends to 2 sqrt(D alpha) as dx -> 0 and is faster on coarse grids."""
    lam_star = np.sqrt(alpha / D)
    lams = np.logspace(np.log10(lam_star) - 3, np.log10(50 / dx), 200_000)
    with np.errstate(over="ignore"):
        speeds = (alpha + 2 * D * (np.cosh(lams * dx) - 1) / dx**2) / lams
    return float(speeds.min())


# ------------------------------------------------------------- plotting

def plot_snapshots(frames, title, vmax, ncols, dt, cmap="viridis", label="tumour cell density"):
    """Draw {step: 2D array} as a grid of images with a shared colour bar."""
    nrows = int(np.ceil(len(frames) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.2 * ncols, 3.2 * nrows), squeeze=False)
    for ax in axes.flat:
        ax.axis("off")
    for ax, (step, frame) in zip(axes.flat, frames.items()):
        im = ax.imshow(frame, origin="lower", cmap=cmap, vmin=0, vmax=vmax)
        ax.set_title(f"step {step}  (t = {step * dt:g})")
    fig.colorbar(im, ax=axes, shrink=0.8, label=label)
    fig.suptitle(title)
    plt.show()
