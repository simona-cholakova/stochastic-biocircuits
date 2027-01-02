import tellurium as te
import matplotlib.pyplot as plt
from pathlib import Path

# Paths
ROOT = next(p for p in Path(__file__).resolve().parents
            if (p / "bio-models").is_dir())

NAME = Path(__file__).stem.replace("_baseline_test", "")
MODEL_PATH = ROOT / "bio-models/gates/baseline" / f"{NAME.upper()}.ant"
RESULTS_DIR = ROOT / "results/baseline"

RESULTS_DIR.mkdir(exist_ok=True)

# Load model
r = te.loada(MODEL_PATH.read_text(encoding="utf-8-sig"))

# Select molecular species
species = r.model.getFloatingSpeciesIds() # type: ignore
selections = ["time"] + [f"[{s}]" for s in species]

# Deterministic simulation
r.resetToOrigin()
r.integrator = "cvode"
det = r.simulate(0, 50, 500, selections)

# Stochastic simulation (Gillespie)
stoch = None

try:
    r.resetToOrigin()
    r.integrator = "gillespie"
    r.integrator.seed = 42
    stoch = r.simulate(0, 50, 500, selections)
except Exception as e:
    print(f"Stochastic simulation failed: {e}")

# Plot simulations
fig, axes = plt.subplots(
    len(species), 1,
    figsize=(10, 3 * len(species)),
    squeeze=False
)

for i, s in enumerate(species):
    ax = axes[i, 0]

    ax.plot(det[:, 0], det[:, i + 1],
            label="Deterministic", linewidth=2)

    if stoch is not None:
        ax.step(stoch[:, 0], stoch[:, i + 1],
                label="Stochastic", where="post", alpha=0.7)

    ax.set_xlabel("Time")
    ax.set_ylabel(f"{s} concentration")
    ax.legend()
    ax.grid(alpha=0.3)

fig.suptitle(
    f"{NAME.replace('_', ' ').title()}: Deterministic vs Stochastic"
)

plt.tight_layout()

# Save and display plot
plt.savefig(
    RESULTS_DIR / f"{NAME}_baseline_test1.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()
