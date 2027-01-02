import tellurium as te
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "bio-models").is_dir())
MODEL_PATH = ROOT / "bio-models/gates/scaled/SCALED_REPRESSILATOR.ant"
RESULTS_DIR = ROOT / "results/scaled"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

MODEL_TEXT = MODEL_PATH.read_text(encoding="utf-8-sig")

PROTEINS = ["PX_norm", "PY_norm", "PZ_norm"]  # LacI, TetR, cI (normalised)
LABELS = {"PX_norm": "LacI (PX)", "PY_norm": "TetR (PY)", "PZ_norm": "cI (PZ)"}
COLORS = {"PX_norm": "tab:blue", "PY_norm": "tab:orange", "PZ_norm": "tab:green"}


def run(omega, integrator, seed=None, t_end=600, points=3000):
    r = te.loada(MODEL_TEXT)  # fresh model each time, so nothing carries over
    r.integrator = integrator  # set the integrator first
    if seed is not None:
        r.integrator.seed = seed  # then its seed
    r["Omega"] = omega  # system size
    # Baseline initial state is Y (TetR mRNA) = 20 at Omega = 1, so scale the count.
    # (Set as counts; everything else starts at 0.)
    r["Y"] = round(20 * omega)
    return r.simulate(0, t_end, points, ["time"] + PROTEINS)


omegas = [1, 10, 100]  # molecules per unit of normalised concentration

# The deterministic result is the same for every Omega (in normalised units),
# so it is computed once.
det = run(1, "cvode")

fig, axes = plt.subplots(len(omegas), 1, figsize=(10, 3 * len(omegas)), squeeze=False)

for row, omega in enumerate(omegas):
    ax = axes[row, 0]
    stoch = run(omega, "gillespie", seed=42)

    for i, name in enumerate(PROTEINS):
        ax.plot(det[:, 0], det[:, i + 1], "--", color=COLORS[name], linewidth=1,
                alpha=0.6)
        ax.step(stoch[:, 0], stoch[:, i + 1], where="post", color=COLORS[name],
                alpha=0.8, label=LABELS[name])

    ax.set_title(f"Gillespie, Omega={omega} (dashed = deterministic)")
    ax.set_xlabel("Time (min)")
    ax.set_ylabel("protein / Omega")
    ax.legend(loc="upper right")
    ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(RESULTS_DIR / "repressilator_scaled_test1.png", dpi=300, bbox_inches="tight")
plt.close()  # close() instead of show(), so it doesn't block
