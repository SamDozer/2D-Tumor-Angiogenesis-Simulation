"""Growth of a tumour spheroid limited by nutrient diffusion (notebook 18).

A spheroid has no blood vessels: nutrient enters through its surface and is used at a
constant rate by living cells. Once the radius R passes Rc the nutrient no longer
reaches the centre, and a dead core of radius h * R forms. This is the nutrient-only
case of the Greenspan (1972) type of model. Radii are in micrometres, times in days.
"""
import csv
import hashlib

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import f as f_distribution

with open(__file__, "rb") as _f:
    CODE_SHA256 = hashlib.sha256(_f.read().replace(b"\r\n", b"\n")).hexdigest()


def core_fraction(R, Rc):
    """Dead-core radius divided by R: the root of 1 - 3h^2 + 2h^3 = (Rc/R)^2 in [0, 1],
    and 0 while R <= Rc. The cubic is solved exactly with cos(3a) = 4cos(a)^3 - 3cos(a)."""
    q = np.minimum(1.0, (Rc / np.asarray(R, dtype=float))**2)
    return np.where(q >= 1, 0.0, 0.5 + np.cos((2 * np.pi - np.arccos(2 * q - 1)) / 3))


def nutrient_growth(R0, days, s, m, Rc, dt=0.25):
    """Radius on each of `days` (the first is the start, where R = R0), from
    dR/dt = R/3 [s (1 - h^3) - m h^3], with fourth-order Runge-Kutta steps of about dt.
    R0 may be an array; the result has shape (len(days),) + shape of R0."""
    def rate(R):
        h3 = core_fraction(R, Rc)**3
        return R / 3 * (s * (1 - h3) - m * h3)
    R = np.asarray(R0, dtype=float)
    out = [R]
    for a, b in zip(days[:-1], days[1:]):
        steps = max(1, int(np.ceil((b - a) / dt - 1e-9)))
        d = (b - a) / steps
        for _ in range(steps):
            k1 = rate(R)
            k2 = rate(R + d / 2 * k1)
            k3 = rate(R + d / 2 * k2)
            k4 = rate(R + d * k3)
            R = R + d / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        out.append(R)
    return np.array(out)


def logistic_growth(R0, days, r, K):
    """Radius from dR/dt = r R (1 - R/K); same shapes as nutrient_growth."""
    R0 = np.asarray(R0, dtype=float)
    t = (np.asarray(days, dtype=float) - days[0]).reshape((-1,) + (1,) * R0.ndim)
    return K / (1 + (K / R0 - 1) * np.exp(-r * t))


# model name: (function, parameter names, lower bounds, upper bounds)
MODELS = {
    "nutrient": (nutrient_growth, ("s", "m", "Rc"), (0.01, 0.001, 50.0), (3.0, 30.0, 400.0)),
    "logistic": (logistic_growth, ("r", "K"), (0.001, 150.0), (3.0, 2000.0)),
}


def fit(model, days, R, starts=12, seed=0, fixed=None, guess=None):
    """Least-squares fit of a model to mean radii R (one row per day, one column per
    starting size). Days with a missing mean are predicted but not used in the fit.
    Parameters are shared; every column has its own starting radius.
    `starts` random starting guesses are tried and the best is kept; `guess` (a result of
    this function) is tried as well. `fixed` holds some parameters at given values. Returns a dict with "params", "R0", "fitted", "rss",
    "n", "p" (number of fitted values) and "all_rss" (one per starting guess)."""
    function, names, low, high = MODELS[model]
    fixed = fixed or {}
    free = [k for k, name in enumerate(names) if name not in fixed]
    low, high = np.log(low), np.log(high)
    R = np.asarray(R, dtype=float)
    seen = np.isfinite(R).all(axis=1)
    rng = np.random.default_rng(seed)

    def unpack(z):
        """Parameters and starting radii from the logarithms z (one set, or one per row)."""
        z = np.atleast_2d(z)
        values = {names[k]: np.exp(z[:, [i]]) for i, k in enumerate(free)}
        return {**values, **fixed}, np.exp(z[:, len(free):])

    def predict(z):
        params, R0 = unpack(z)
        return function(R0, days, **params)                 # (days, parameter sets, starting sizes)

    def residuals(z):
        return (predict(z)[seen, 0] - R[seen]).ravel()

    def jacobian(z, step=1e-5):
        """Central differences, with all shifted parameter sets solved in one call."""
        shift = step * np.eye(len(z))
        up, down = np.split(predict(np.concatenate([z + shift, z - shift])), 2, axis=1)
        return ((up - down) / (2 * step))[seen].transpose(0, 2, 1).reshape(-1, len(z))

    lower = np.concatenate([low[free], np.log(R[0] * 0.7)])
    upper = np.concatenate([high[free], np.log(R[0] * 1.3)])
    guesses = [np.concatenate([rng.uniform(low[free], high[free]), np.log(R[0])]) for _ in range(starts)]
    if guess is not None:
        z = np.concatenate([np.log([guess["params"][names[k]] for k in free]), np.log(guess["R0"])])
        guesses.append(np.clip(z, lower + 1e-9, upper - 1e-9))
    runs = [least_squares(residuals, z, jacobian, bounds=(lower, upper), x_scale="jac",
                          xtol=1e-10, ftol=1e-12, gtol=1e-10, max_nfev=200) for z in guesses]
    best = min(runs, key=lambda run: run.cost)
    params, R0 = unpack(best.x)
    return {"params": {k: float(np.squeeze(params[k])) for k in names}, "R0": R0[0], "fitted": predict(best.x)[:, 0],
            "rss": float(2 * best.cost), "n": int(R[seen].size), "p": len(best.x), "all_rss": sorted(float(2 * r.cost) for r in runs)}


def profile_interval(model, days, R, best, name, grid, starts=1):
    """Approximate 95 % range of one parameter: the grid values for which the best fit
    of all the others stays within the F-test limit. Each grid value starts from its
    neighbour's fit and from `starts` random guesses as well. Returns (low, high, rss on the grid)."""
    grid = np.asarray(grid, dtype=float)
    rss = np.empty(len(grid))
    middle = int(np.argmin(np.abs(np.log(grid / best["params"][name]))))
    for order in (range(middle, len(grid)), range(middle - 1, -1, -1)):
        last = best
        for i in order:
            last = fit(model, days, R, starts=starts, fixed={name: float(grid[i])}, guess=last)
            rss[i] = last["rss"]
    free = best["n"] - best["p"]
    inside = grid[rss <= best["rss"] * (1 + f_distribution.ppf(0.95, 1, free) / free)]
    return (float(inside.min()), float(inside.max()), rss) if inside.size else (np.nan, np.nan, rss)


def load(path, cell_line, sizes, days, column="R"):
    """Mean, standard deviation and count of `column` for each day (rows) and starting
    size (columns). Rows with a missing value are left out; the last result is how many."""
    cells, skipped = {}, 0
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            key = (float(row["Day"]), int(row["InitialCondition"]))
            if row["CellLine"] != cell_line or key[0] not in days or key[1] not in sizes:
                continue
            value = float(row[column]) if row[column] not in ("", "NA", "missing") else np.nan
            if np.isfinite(value):
                cells.setdefault(key, []).append(value)
            else:
                skipped += 1
    table = lambda g: np.array([[g(cells[d, k]) if (d, k) in cells else np.nan for k in sizes] for d in days], dtype=float)
    return table(np.mean), table(np.std), table(len), skipped
