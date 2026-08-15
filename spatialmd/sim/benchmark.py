"""Head-to-head benchmark: our composition-aware method vs the
Hashimoto/DeepCOLOR colocalisation baseline.

Two generative scenarios share the *same* tissue geometry (a smooth
epithelial -> stromal gradient with a Treg-rich interface):

* **S1 (true specific ligand axis)** -- only MDK carries an extra
  "interface bump": MDK-high epithelial cells are specifically those apposed
  to Tregs. Generic epithelial / proliferation markers do NOT carry the bump.
* **S2 (confounded composition gradient)** -- MDK AND the generic epithelial
  markers all carry the same interface bump (e.g. MDK is expressed in a
  proliferative epithelial zone that merely *borders* a Treg-rich stroma, as
  do MKI67 / TOP2A). There is no specific ligand-receptor recruitment; the
  apparent "MDK-high epithelium <-> Treg" colocalisation is shared by every
  epithelial marker.

Both methods should flag S1. The difference is S2: the Hashimoto baseline
reports an axis (it only sees that MDK is spatially patterned), whereas our
specificity ladder shows MDK is *not* distinct from generic epithelial
markers -> correctly flagged as confounded.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..methods.ours import run_ours
from ..methods.hashimoto import run_hashimoto

DEFAULT_CONTROLS = ("KRT8", "EPCAM", "MKI67", "TOP2A", "CDH1")

# candidate niche targets for the MDK -> Treg / stroma axis
DEFAULT_TARGETS = [
    ("MDK-high epithelium apposed to Tregs", "treg_density", "+"),
    ("MDK-high epithelium apposed to stroma", "immune_frac", "+"),
]


def _gradient(H, W, seed):
    rng = np.random.default_rng(seed)
    x = np.linspace(0, 1, W)
    y = np.linspace(0, 1, H)
    X, Y = np.meshgrid(x, y)
    g = np.clip(0.5 + (X - 0.5) * 1.2 + 0.15 * rng.normal(size=(H, W)), 0, 1)
    return g, rng


def generate_scenario(scenario, seed=0, H=60, W=60,
                      control_genes=DEFAULT_CONTROLS):
    """Generate a synthetic spatial field for scenario ``"S1"`` or ``"S2"``.

    Returns ``dict(expr, meta, scenario, control_genes, epi_col)`` where
    ``expr`` is a DataFrame (location x genes) and ``meta`` carries the
    composition fields used by both methods.
    """
    if scenario not in ("S1", "S2"):
        raise ValueError(f"unknown scenario {scenario!r}; use 'S1' or 'S2'")
    g, rng = _gradient(H, W, seed)
    epi_frac = 1.0 - g
    immune_frac = g
    bump = np.exp(-((g - 0.5) / 0.12) ** 2)          # interface (g ~ 0.5)
    treg_density = np.clip(g + 0.5 * bump, 0, 1)      # high on stroma + interface
    noise = lambda: 0.05 * rng.normal(size=(H, W))
    generic_epi = np.clip(0.8 * epi_frac + 0.1 + noise(), 0, None)

    if scenario == "S1":
        ctrl_bump = 0.0                               # only MDK is specific
    else:  # S2: confound -- controls share the interface bump
        ctrl_bump = 1.2 * bump

    MDK = np.clip(generic_epi + 1.2 * bump + noise(), 0, None)
    SDC4 = np.clip(0.7 * g + 0.05 * rng.normal(size=(H, W)), 0, None)

    expr = {"MDK": MDK.ravel(), "SDC4": SDC4.ravel()}
    for c in control_genes:
        base = np.clip(0.8 * epi_frac + 0.1 + ctrl_bump + noise(), 0, None)
        expr[c] = base.ravel()

    meta = pd.DataFrame({
        "epi_frac": epi_frac.ravel(),
        "immune_frac": immune_frac.ravel(),
        "treg_density": treg_density.ravel(),
    })
    expr = pd.DataFrame(expr)
    return dict(expr=expr, meta=meta, scenario=scenario,
                control_genes=list(control_genes), epi_col="epi_frac")


def evaluate_one(data, targets=DEFAULT_TARGETS, seed=20260814,
                 n_perm_label=500):
    """Run both methods on one scenario and return their verdicts."""
    ours = run_ours(data["expr"], data["meta"], targets, marker="MDK",
                    control_genes=data["control_genes"], epi_col=data["epi_col"],
                    n_perm_label=n_perm_label, seed=seed)
    h = run_hashimoto(data["expr"], data["meta"], targets, marker="MDK",
                      receptor="SDC4", epi_col=data["epi_col"],
                      n_perm_label=n_perm_label, seed=seed)
    return dict(
        scenario=data["scenario"],
        ours_specific=bool(ours["verdict_specific"]),
        ours_z=float(ours["assoc"]["z_label"].iloc[0]),
        ours_obs=float(ours["assoc"]["observed"].iloc[0]),
        hashimoto_detected=bool(h["detected"]),
        hashimoto_detected_any=bool(h["detected"]),
        hashimoto_axis=float(h["_raw"]["axis_strength"].iloc[0]),
        hashimoto_p=float(h["_raw"]["naive_p"].iloc[0]),
    )


def run_benchmark(n=40, seed=1, H=60, W=60, n_perm_label=500,
                  control_genes=DEFAULT_CONTROLS, targets=DEFAULT_TARGETS):
    """Run ``n`` replicates of S1 and S2; return a summary dict.

    Metrics:
      * sensitivity   = P(correctly flag | S1)
      * false_pos     = P(call specific / detect | S2)
    For a useful method we want sensitivity high AND false_pos low.
    """
    recs = []
    for scen in ("S1", "S2"):
        base = seed * 100003 + (0 if scen == "S1" else 7919)
        for r in range(n):
            data = generate_scenario(scen, seed=base + r, H=H, W=W,
                                     control_genes=control_genes)
            recs.append(evaluate_one(data, targets=targets,
                                      n_perm_label=n_perm_label))
    df = pd.DataFrame(recs)

    out = {"n_per_scenario": n, "records": df}
    for meth, col in (("ours", "ours_specific"), ("hashimoto", "hashimoto_detected")):
        s1 = df[df.scenario == "S1"][col]
        s2 = df[df.scenario == "S2"][col]
        out[f"{meth}_sensitivity"] = float(s1.mean())
        out[f"{meth}_false_pos"] = float(s2.mean())
    out["ours_fpr_lower_than_hashimoto"] = (
        out["ours_false_pos"] < out["hashimoto_false_pos"])
    return out
