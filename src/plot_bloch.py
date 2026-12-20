import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

df = pd.read_csv("src/result.csv", index_col=False);

col_x = "x_ga" if "x_ga" in df.columns else "x"
col_y = "y_ga" if "y_ga" in df.columns else "y"
col_z = "z_ga" if "z_ga" in df.columns else "z"
col_state = "tahap" if "tahap" in df.columns else "state"

# 3D bloch sphere
fig = plt.figure(figsize=(7, 7))
ax = fig.add_subplot(111, projection="3d")

# wireframe
u = np.linspace(0, 2 * np.pi, 30)
v = np.linspace(0, np.pi, 20)
sx = np.outer(np.cos(u), np.sin(v))
sy = np.outer(np.sin(u), np.sin(v))
sz = np.outer(np.ones_like(u), np.cos(v))
ax.plot_wireframe(sx, sy, sz, color="lightgray", alpha=0.35, linewidth=0.6)

# x, y, z axis
ax.plot([-1.1, 1.1], [0, 0], [0, 0], color="gray", linestyle="--", linewidth=0.8)
ax.plot([0, 0], [-1.1, 1.1], [0, 0], color="gray", linestyle="--", linewidth=0.8)
ax.plot([0, 0], [0, 0], [-1.1, 1.1], color="gray", linestyle="--", linewidth=0.8)
ax.text(1.2, 0, 0, "X", fontsize=10, fontweight="bold")
ax.text(0, 1.2, 0, "Y", fontsize=10, fontweight="bold")
ax.text(0, 0, 1.2, "|0⟩ (Z+)", fontsize=10, fontweight="bold", ha="center")
ax.text(0, 0, -1.25, "|1⟩ (Z-)", fontsize=10, fontweight="bold", ha="center")

# color per state
colors = {
    "superposition": "#1f77b4",
    "Superposisi": "#1f77b4",
    "phaseshift": "#ff7f0e",
    "PhaseShift": "#ff7f0e",
    "pauliX": "#2ca02c",
    "PauliX": "#2ca02c",
}

for state_name, group in df.groupby(col_state, sort=False):
    ax.plot(
        group[col_x], group[col_y], group[col_z],
        label=state_name,
        color=colors.get(state_name, "red"),
        linewidth=2.5,
    )

# start vs final
ax.scatter(df[col_x].iloc[0], df[col_y].iloc[0], df[col_z].iloc[0],
           color="black", s=60, label="Start |0⟩")
ax.scatter(df[col_x].iloc[-1], df[col_y].iloc[-1], df[col_z].iloc[-1],
           color="crimson", s=60, marker="X", label="End |1⟩")

ax.set_title("Qubit Evolution on Bloch Sphere (Geometric Algebra)", pad=15)
ax.set_box_aspect([1, 1, 1])
ax.legend(loc="upper right", fontsize=8)
plt.tight_layout()
plt.savefig("bloch_sphere.png", dpi=300)

# p0 and p1 probability
P0 = (1.0 + df[col_z]) / 2.0
P1 = (1.0 - df[col_z]) / 2.0
plt.figure(figsize=(8, 4.5))
plt.plot(df["step"], P0, label="P(|0⟩)", color="#1f77b4", linewidth=2)
plt.plot(df["step"], P1, label="P(|1⟩)", color="#d62728", linewidth=2, linestyle="--")

plt.title("Measurement Probabilities Over Evolution Steps")
plt.xlabel("Step")
plt.ylabel("Probability")
plt.ylim(-0.05, 1.05)
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()
plt.savefig("probabilities.png", dpi=300)

print("File saved as bloch_sphere.png and probabilities.png")
plt.show()
