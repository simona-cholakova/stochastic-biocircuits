import tellurium as te
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "bio-models").is_dir())
MODEL_PATH = ROOT / "bio-models/gates/scaled/SCALED_TOGGLE_SWITCH.ant"
RESULTS_DIR = ROOT / "results/scaled"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

MODEL_TEXT = MODEL_PATH.read_text(encoding="utf-8-sig")

# Two stable states at IPTG = 0, as normalised (U, V) starting values
# (from the deterministic test run noted in SCALED_TOGGLE_SWITCH.ant).
STATES = {
    "U-high (U~156, V~0)": (156, 0),
    "V-high (U~0.33, V~11.7)": (0.33, 11.7),
}


def run(omega, U0, V0, integrator, seed=None, t_end=100, points=1000):
    r = te.loada(MODEL_TEXT)  # fresh model each time, so nothing carries over
    r.integrator = integrator  # set the integrator first
    if seed is not None:
        r.integrator.seed = seed  # then its seed
    r["Omega"] = omega  # system size
    r["IPTG"] = 0  # no induction: state retention / spontaneous switching test
    r["N_U"] = round(omega * U0)  # initial COUNTS = Omega * normalised value
    r["N_V"] = round(omega * V0)
    return r.simulate(0, t_end, points, ["time", "U", "V"])


omegas = [1, 10, 100]  # molecules per unit of normalised concentration

fig, axes = plt.subplots(len(STATES), 2, figsize=(14, 3.5 * len(STATES)), squeeze=False)

for row, (state_name, (U0, V0)) in enumerate(STATES.items()):
    det = run(1, U0, V0, "cvode")

    for col, (name, idx) in enumerate([("U", 1), ("V", 2)]):
        ax = axes[row, col]
        ax.plot(det[:, 0], det[:, idx], "k", linewidth=2, label="Deterministic")

        for omega in omegas:
            stoch = run(omega, U0, V0, "gillespie", seed=42)
            ax.step(
                stoch[:, 0],
                stoch[:, idx],
                where="post",
                alpha=0.7,
                label=f"Gillespie, Omega={omega}",
            )

        ax.set_title(f"Start {state_name}: {name}")
        ax.set_xlabel("Time")
        ax.set_ylabel(f"{name} = N_{name} / Omega")
        ax.legend()
        ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(RESULTS_DIR / "toggle_switch_scaled_test1.png", dpi=300, bbox_inches="tight")
plt.close()  # close() instead of show(), so it doesn't block
