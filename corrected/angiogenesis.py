"""Shared building blocks for the notebooks in corrected/notebooks/.

The notebooks import this file (it sits one folder above them), and the
tests in corrected/tests/ check it. Grid quantities are in grid units:
delta_x is the cell size and delta_t the time step.
"""
import hashlib

import numpy as np


# Fingerprint of this file as it was when imported: save_results records it, so a
# result can be traced to the exact code that produced it.
with open(__file__, "rb") as _f:      # line endings normalised: same hash on Windows and Linux
    CODE_SHA256 = hashlib.sha256(_f.read().replace(b"\r\n", b"\n")).hexdigest()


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
                       supply_ratio=0.1, substeps=20, cutoff=1e-3, bc="periodic", record_every=1.0,
                       snapshot_steps=()):
    """Run the extension model (notebook 06) and return its key outputs.

    Nutrient consumption is lam = D_c / L^2, so L is how far nutrient reaches
    into a dense tumour, and the supply rate is s = supply_ratio * lam. Angiogenesis
    runs at beta_left on the left half and beta_right on the right half.
    `substeps` is raised automatically if the nutrient update would be unstable.

    Returns a dict with:
      "n", "c", "V"       final fields;
      "t", "left", "right" mean tumour density over time in the two patches;
      "mass"              total tumour amount (sum of n times cell area) over time;
      "mean_c"            tumour-weighted mean nutrient level over time;
      "starved"           share of the tumour (weighted by n) whose nutrient is
                          below starved_threshold, over time;
      "V_left", "V_right" mean vessel density in the two patches over time;
      "starved_threshold" nutrient_equilibrium(1, supply_ratio, n_max) + 0.05,
                          i.e. just above what a tumour without new vessels settles at;
      "snapshots"         {step: (n, c, V)} for each step in snapshot_steps;
      "substeps"          the stable number of nutrient sub-steps actually used.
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
    threshold = float(nutrient_equilibrium(1.0, supply_ratio, n_max)) + 0.05
    snapshot_steps = set(snapshot_steps)
    out = {"t": [], "left": [], "right": [], "mass": [], "mean_c": [], "starved": [],
           "V_left": [], "V_right": [],
           "starved_threshold": threshold, "snapshots": {}, "substeps": substeps}
    for step in range(1, steps + 1):
        n, c, V = nutrient_step(n, c, V, beta, D, alpha0, n_max, v_max, D_c, lam, s,
                                dt, substeps, dx, bc)
        if step % every == 0 or step == steps:          # always record the end
            total = n.sum()
            out["t"].append(step * dt)
            out["left"].append(patch_mean(n, LEFT_PATCH))
            out["right"].append(patch_mean(n, RIGHT_PATCH))
            out["mass"].append(float(total * dx * dx))
            out["mean_c"].append(float((n * c).sum() / total) if total > 0 else np.nan)
            out["starved"].append(float(n[c < threshold].sum() / total) if total > 0 else np.nan)
            out["V_left"].append(patch_mean(V, LEFT_PATCH))
            out["V_right"].append(patch_mean(V, RIGHT_PATCH))
        if step in snapshot_steps:
            out["snapshots"][step] = (n.copy(), c.copy(), V.copy())
    out.update(n=n, c=c, V=V)
    return out


def angiogenesis_benefit(beta=0.5, **params):
    """Effect of angiogenesis in model 06, measured on the same piece of tissue.

    Runs the model twice: angiogenesis active in the right half (beta) and a control
    with no angiogenesis anywhere, and compares the right patch of the two runs.
    (Comparing the right patch with the left patch of one run would also count the
    tumour's starting position, which overlaps the right patch more.)
    Returns (density without angiogenesis, density with angiogenesis, benefit in %)."""
    control = run_nutrient_model(0.0, 0.0, **params)["right"][-1]
    active = run_nutrient_model(0.0, beta, **params)["right"][-1]
    return control, active, 100 * (active / control - 1)


# ------------------------------------------------- vessel migration (notebook 16)

def taxis_tendency(V, g, chi, dx):
    """Chemotaxis term -div(chi V grad g) for a 2D field, with first-order upwind
    fluxes on the cell faces and zero flux through the domain edges, so the total
    of V is conserved exactly. Returns the tendency and the largest face speed
    |chi grad g|, which sets the stable time step."""
    T = np.zeros_like(V)
    u = chi * (g[:, 1:] - g[:, :-1]) / dx                   # faces between columns
    F = u * np.where(u > 0, V[:, :-1], V[:, 1:])
    T[:, :-1] -= F / dx
    T[:, 1:] += F / dx
    w = chi * (g[1:, :] - g[:-1, :]) / dx                   # faces between rows
    G = w * np.where(w > 0, V[:-1, :], V[1:, :])
    T[:-1, :] -= G / dx
    T[1:, :] += G / dx
    speed = max(float(np.abs(u).max(initial=0.0)), float(np.abs(w).max(initial=0.0)))
    return T, speed


def _near(mask, cells):
    """Cells within `cells` grid steps (4-neighbour) of a True cell of `mask`."""
    out = mask.copy()
    for _ in range(cells):
        p = np.pad(out, 1)
        out = out | p[:-2, 1:-1] | p[2:, 1:-1] | p[1:-1, :-2] | p[1:-1, 2:]
    return out


def run_angiogenesis_switch(mode="active", *, size=200, height=None, dx=1.0, dt=0.1, t_end=300.0,
                            D=0.2, alpha0=1.0, n_max=1.0, D_c=40.0, L=8.0, supply_ratio=0.1,
                            L_tissue=20.0, band=5.0, V_parent=2.0, v_max=4.0, seed_V=0.1,
                            D_g=20.0, delta=0.05, sigma=1.0, mu=0.1, D_V=0.05, chi=5.0, beta=1.0,
                            tumour_x=40.0, tumour_sigma=10.0, A=0.05, cutoff=1e-3,
                            death=0.0, c_death=0.15, record_every=1.0, snapshot_times=()):
    """Avascular-to-vascular switch (notebook 16): a tumour near one parent vessel, with new
    vessels that sprout from it, climb a VEGF gradient and multiply. With the default
    settings the tumour is adjacent to the parent strip at detected new-vessel arrival.

    Fields (no-flux edges):
      n  tumour:    n_t = D lap n + alpha0 n (n_max c - n)/n_max - death n max(0, (c_death - c)/c_death)
      c  nutrient:  c_t = D_c lap c + s (V0 + Vn)(1 - c) - lam_h c - lam n c
      g  VEGF:      g_t = D_g lap g + sigma n (1 - c) - delta g - mu (V0 + Vn) g
      Vn new vessels: Vn_t = D_V lap Vn - div(chi Vn grad g) + beta Vn g (1 - (V0 + Vn)/v_max)
    V0 is a fixed parent vessel (density V_parent in the strip x < band); new vessels
    start as seed_V in the same strip. lam = D_c / L^2 (uptake by tumour),
    lam_h = D_c / L_tissue^2 (uptake by healthy tissue), s = supply_ratio * lam.
    The nutrient starts at its tumour-free steady state.

    The box is `size` wide (x, away from the parent vessel) and `height` long (y, along
    the vessel; default: same as size). The tumour spreads along the vessel, so for long
    runs choose a height that keeps "wall_gap" well above zero: once the tumour touches
    the closed ends of the box its growth slows for that reason alone.

    mode: "active"; "blocked" (D_V = chi = beta = 0); "chemotaxis_only" (legacy name: diffusion and chemotaxis, beta = 0);
    "growth_only" (D_V = chi = 0).

    Returns a dict with time series "t", "mass", "mean_c" (tumour-weighted mean
    nutrient), "vessels" (total new vessels), "front" (x position of the new-vessel front, the largest x where
    the column maximum of Vn is >= 0.5), "tumour_edge" (smallest x with n >= 0.05, i.e. the
    tumour side facing the parent vessel), "tumour_far_edge" (largest x with n >= 0.05),
    "wall_gap" (distance from the tumour to the nearer end of the box in y), "near_tumour" (largest Vn within 5 cells of
    the tumour, i.e. of n >= 0.05); "arrival" (first time near_tumour >= 0.5, or None);
    "snapshots" {time: (n, c, g, Vn)}; final fields; and the sub-step counts used.
    """
    if mode not in ("active", "blocked", "chemotaxis_only", "growth_only"):
        raise ValueError(f"unknown mode {mode!r}")
    if mode in ("blocked", "growth_only"):
        D_V, chi = 0.0, 0.0
    if mode in ("blocked", "chemotaxis_only"):
        beta = 0.0
    l = int(round(size / dx))
    height = size if height is None else height
    rows = int(round(height / dx))
    X = np.broadcast_to(np.arange(l) * dx, (rows, l))
    Y = np.broadcast_to(np.arange(rows)[:, None] * dx, (rows, l))
    lam, lam_h = D_c / L**2, D_c / L_tissue**2
    s = supply_ratio * lam
    check_stability(D, dt, dx)
    k_c = max(1, int(np.ceil(max(D_c * dt / (0.2 * dx**2),
                                 (8 * D_c / dx**2 + s * max(V_parent, v_max) + lam * n_max + lam_h) * dt / 1.8))))
    dt_c = dt / k_c

    V0 = np.where(X < band, V_parent, 0.0)
    Vn = np.where(X < band, seed_V, 0.0)
    n = A * np.exp(-((X - tumour_x)**2 + (Y - height / 2)**2) / (2 * tumour_sigma**2))
    if cutoff:
        n[n < cutoff] = 0.0
    c = np.zeros((rows, l))
    for _ in range(int(np.ceil(5 / lam_h / dt_c))):     # tumour-free steady state (5 relaxation times)
        c = c + dt_c * (D_c * laplacian(c, dx, "noflux") + s * V0 * (1 - c) - lam_h * c)
    g = np.zeros((rows, l))

    steps = int(round(t_end / dt))
    every = max(1, int(round(record_every / dt)))
    snap_steps = {int(round(t / dt)): t for t in snapshot_times}
    out = {"t": [], "mass": [], "mean_c": [], "vessels": [], "front": [], "tumour_edge": [],
           "tumour_far_edge": [], "wall_gap": [], "near_tumour": [], "snapshots": {}, "nutrient_substeps": k_c, "max_vessel_substeps": 0}
    for step in range(1, steps + 1):
        V = V0 + Vn
        # nutrient: more sub-steps if new vessels pushed the total above the assumed maximum
        k = max(k_c, int(np.ceil((8 * D_c / dx**2 + s * float(V.max()) + lam * n_max + lam_h) * dt / 1.8)))
        out["nutrient_substeps"] = max(out["nutrient_substeps"], k)
        for _ in range(k):
            c = c + (dt / k) * (D_c * laplacian(c, dx, "noflux") + s * V * (1 - c) - lam_h * c - lam * n * c)
        # VEGF and new vessels: each sub-step is sized from the current fields, so that
        # outflow from any cell (chemotaxis + diffusion) and decay stay below 80 % per sub-step
        remaining, count = dt, 0
        while remaining > 1e-12 * dt:
            T, speed = taxis_tendency(Vn, g, chi, dx)
            rate = (4 * speed / dx + 4 * max(D_V, D_g) / dx**2 + delta + mu * float((V0 + Vn).max())
                    + beta * float(g.max(initial=0.0)) * max(1.0, float((V0 + Vn).max()) / v_max))
            h = min(remaining, 0.8 / rate) if rate > 0 else remaining
            g_next = g + h * (D_g * laplacian(g, dx, "noflux") + sigma * n * (1 - c) - delta * g - mu * (V0 + Vn) * g)
            Vn = Vn + h * (D_V * laplacian(Vn, dx, "noflux") + T + beta * Vn * g * (1 - (V0 + Vn) / v_max))
            g = g_next
            remaining -= h
            count += 1
        out["max_vessel_substeps"] = max(out["max_vessel_substeps"], count)
        n = n + dt * (D * laplacian(n, dx, "noflux") + alpha0 * n * (n_max * c - n) / n_max
                      - death * n * np.maximum(0.0, (c_death - c) / c_death))
        if step % every == 0 or step == steps:
            total = n.sum()
            tumour = n >= 0.05
            cols = np.nonzero(Vn.max(axis=0) >= 0.5)[0]
            out["t"].append(step * dt)
            out["mass"].append(float(total * dx * dx))
            out["mean_c"].append(float((n * c).sum() / total) if total > 0 else np.nan)
            out["vessels"].append(float(Vn.sum() * dx * dx))
            out["front"].append(float(cols.max() * dx) if cols.size else np.nan)
            edge_cols = np.nonzero(tumour.any(axis=0))[0]
            out["tumour_edge"].append(float(edge_cols.min() * dx) if edge_cols.size else np.nan)
            out["tumour_far_edge"].append(float(edge_cols.max() * dx) if edge_cols.size else np.nan)
            edge_rows = np.nonzero(tumour.any(axis=1))[0]
            out["wall_gap"].append(float(min(edge_rows.min(), rows - 1 - edge_rows.max()) * dx) if edge_rows.size else np.nan)
            out["near_tumour"].append(float(Vn[_near(tumour, int(round(5 / dx)))].max()) if tumour.any() else 0.0)
        if step in snap_steps:
            out["snapshots"][snap_steps[step]] = (n.copy(), c.copy(), g.copy(), Vn.copy())
    out["arrival"] = next((t for t, v in zip(out["t"], out["near_tumour"]) if v >= 0.5), None)
    out.update(n=n, c=c, g=g, Vn=Vn, V0=V0)
    return out


# ------------------------------------------------------------- analysis

def morris_elementary_effects(f, bounds, r=10, levels=4, seed=0):
    """Morris screening: a cheap global sensitivity analysis.

    f(params) takes a dict {name: value} and returns a float or a 1D array of
    outputs. bounds is {name: (low, high, "lin" or "log")}. Each of the r
    trajectories starts at a random point of a `levels`-level grid on the unit
    cube and moves one parameter at a time by delta = levels / (2 (levels - 1)),
    so it costs r * (k + 1) calls of f for k parameters.

    Elementary effects are measured in unit-cube coordinates, i.e. normalised
    by each parameter's range (on a log scale for "log" bounds), so they can be
    compared across parameters. Returns a dict with, per parameter name,
    "mu_star" (mean absolute effect: overall importance) and "sigma" (standard
    deviation of the effects: nonlinearity and/or interactions), each an array
    over outputs, plus "evaluations".
    """
    rng = np.random.default_rng(seed)
    names = list(bounds)
    k = len(names)
    delta = levels / (2 * (levels - 1))
    base_levels = np.arange(levels)[np.arange(levels) / (levels - 1) + delta <= 1 + 1e-12] / (levels - 1)

    def to_params(u):
        params = {}
        for name, ui in zip(names, u):
            low, high, scale = bounds[name]
            params[name] = low * (high / low) ** ui if scale == "log" else low + ui * (high - low)
        return params

    effects = {name: [] for name in names}
    evaluations = 0
    for _ in range(r):
        u = rng.choice(base_levels, size=k)
        y = np.atleast_1d(np.asarray(f(to_params(u)), dtype=float)); evaluations += 1
        for i in rng.permutation(k):
            u = u.copy(); u[i] += delta
            y_new = np.atleast_1d(np.asarray(f(to_params(u)), dtype=float)); evaluations += 1
            effects[names[i]].append((y_new - y) / delta)
            y = y_new
    result = {name: {"mu_star": np.mean(np.abs(e), axis=0), "sigma": np.std(e, axis=0, ddof=1)}
              for name, e in ((n_, np.array(v)) for n_, v in effects.items())}
    result["evaluations"] = evaluations
    return result


def save_results(path, header, rows, params, seed=None):
    """Write rows to a CSV file and a .json sidecar describing how they were made:
    parameters, seed, Python and package versions, the SHA-256 of angiogenesis.py as
    imported ("code_sha256", the exact code used), and the git commit checked out.
    "code_modified" is true if corrected/angiogenesis.py differed from that commit
    when the results were written."""
    import csv, json, os, platform, subprocess
    import matplotlib
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)
    here = os.path.dirname(os.path.abspath(__file__))

    def git(*args):
        """stdout of a git command, or None if git is missing or the command fails."""
        try:
            done = subprocess.run(["git", *args], cwd=here, capture_output=True, text=True, timeout=20)
        except (OSError, subprocess.SubprocessError):
            return None
        return done.stdout.strip() if done.returncode == 0 else None

    commit = git("rev-parse", "HEAD")
    status = git("status", "--porcelain", "--", "angiogenesis.py")
    meta = {
        "file": os.path.basename(path),
        "parameters": params,
        "seed": seed,
        "code_sha256": CODE_SHA256,
        "code_commit": commit,
        "code_modified": None if status is None else status != "",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "matplotlib": matplotlib.__version__,
    }
    with open(os.path.splitext(path)[0] + ".json", "w") as f:
        json.dump(meta, f, indent=2, default=str)
    return meta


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
    import matplotlib.pyplot as plt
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
