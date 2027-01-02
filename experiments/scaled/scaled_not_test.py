import tellurium as te
import matplotlib.pyplot as plt
from pathlib import Path

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "bio-models").is_dir())
MODEL_PATH = ROOT / "bio-models/gates/scaled/SCALED_NOT.ant"
RESULTS_DIR = ROOT / "results/scaled"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

MODEL_TEXT = MODEL_PATH.read_text(encoding="utf-8-sig")


def run(omega, R, integrator, seed=None, t_end=50, points=500):
    r = te.loada(MODEL_TEXT)  # fresh model each time, so nothing carries over
    r.integrator = integrator  # set the integrator first
    if seed is not None:
        r.integrator.seed = seed  # then its seed
    r["Omega"] = omega  # system size
    r["R"] = R  # clamped input (normalised concentration)
    r["P"] = 0  # initial count
    return r.simulate(0, t_end, points, ["time", "P", "P_norm"])


inputs = [0, 100]  # think of it as 0 (LOW) and 1 (HIGH); NOT inverts: LOW in -> HIGH out
omegas = [1, 10, 100]  # molecules per unit of normalised concentration

fig, axes = plt.subplots(len(inputs), 1, figsize=(10, 3 * len(inputs)), squeeze=False)

for row, R in enumerate(inputs):
    ax = axes[row, 0]
    det = run(1, R, "cvode")
    ax.plot(det[:, 0], det[:, 2], "k", linewidth=2, label="Deterministic")

    for omega in omegas:
        stoch = run(omega, R, "gillespie", seed=42)
        ax.step(
            stoch[:, 0],
            stoch[:, 2],
            where="post",
            alpha=0.7,
            label=f"Gillespie, Omega={omega}",
        )

    ax.set_title(f"R={R}")
    ax.set_xlabel("Time")
    ax.set_ylabel("P_norm = P / Omega")
    ax.legend()
    ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig(RESULTS_DIR / "not_scaled_test1.png", dpi=300, bbox_inches="tight")
plt.close()  # close() instead of show(), so it doesn't block
