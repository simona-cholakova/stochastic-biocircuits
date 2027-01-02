import tellurium as te
import matplotlib.pyplot as plt
from pathlib import Path

# Paths
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "bio-models").is_dir())
MODEL_PATH = ROOT / "bio-models/gates/baseline/NOT.ant"
RESULTS_DIR = ROOT / "results/baseline"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
# Load model
r = te.loada(MODEL_PATH.read_text())

# Deterministic simulation
r.resetToOrigin()
r.integrator = "cvode"
det = r.simulate(0, 50, 500, ["time", "[P]"])

# Stochastic simulation (Gillespie)
r.resetToOrigin()
r.integrator = "gillespie"
r.integrator.seed = 42
stoch = r.simulate(0, 50, 500, ["time", "[P]"])

# Plot simulations
plt.figure(figsize=(10, 5))

plt.plot(det[:, 0], det[:, 1], label="Deterministic", linewidth=2)
plt.step(stoch[:, 0], stoch[:, 1], label="Stochastic", where="post", alpha=0.7)

plt.title("NOT Gate: Deterministic vs Stochastic")
plt.xlabel("Time")
plt.ylabel("Protein P concentration")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

# Save and display plot
plt.savefig(
    RESULTS_DIR / "not_baseline_test1.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()
