"""
TIMO-v2 Oncology Diagnostic and Flight Trajectory Analysis Utility.
Inspired by SAT 3 (flyfly_sat) fly_analysis.py, adapted for precision oncology Boolean networks.

Usage:
    python flyfly_oncology/fly_analysis.py <path_to_run_dir>
    python flyfly_oncology/fly_analysis.py --latest
"""

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np

# Force headless Matplotlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401


def load_jsonl(path: Path) -> List[Dict]:
    records = []
    if not path.exists():
        return records
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                records.append(json.loads(line))
            except Exception:
                continue
    return records


def analyze_and_plot_run(run_dir: Path) -> Dict:
    run_dir = Path(run_dir).resolve()
    print(f"\n[+] Analyzing TIMO-v2 Run Directory: {run_dir}")

    # Load artifacts
    traj_p = run_dir / "trajectory.jsonl"
    tele_p = run_dir / "02_brain_state_timeseries.jsonl"
    sol_p = run_dir / "04_final_biomedical_solution.json"
    manifest_p = run_dir / "01_inputs_and_config_manifest.json"

    records = load_jsonl(tele_p)
    if not records:
        records = load_jsonl(traj_p)

    if not records:
        print(f"[-] No trajectory or telemetry records found in {run_dir}")
        return {}

    summary = {}
    if sol_p.exists():
        try:
            with open(sol_p, "r", encoding="utf-8") as f:
                summary = json.load(f)
        except Exception:
            pass

    manifest = {}
    if manifest_p.exists():
        try:
            with open(manifest_p, "r", encoding="utf-8") as f:
                manifest = json.load(f)
        except Exception:
            pass

    model_name = summary.get("model_name") or manifest.get("model_name", "Biomedical Cancer Network")
    active_drugs = summary.get("active_drugs", [])
    drugs_str = " + ".join(active_drugs) if active_drugs else "None"
    is_solved = summary.get("status") in ("biomedical_verified", "sat_solved", "SOLVED")
    tier_str = summary.get("regimen_tier", "NONE")

    s = np.array([r.get("s", r.get("step", i)) for i, r in enumerate(records)], dtype=np.float64)
    u = np.array([r.get("u", r.get("unsat", 0)) for r in records], dtype=np.float64)
    best_u = np.minimum.accumulate(u)

    # Spatial coordinates
    pos_x = np.array([r.get("pos", {}).get("x", r.get("pos_x", 0.0)) for r in records], dtype=np.float64)
    pos_y = np.array([r.get("pos", {}).get("y", r.get("pos_y", 0.0)) for r in records], dtype=np.float64)
    pos_z = np.array([r.get("pos", {}).get("z", r.get("pos_z", 0.0)) for r in records], dtype=np.float64)

    # Neuromodulators
    gaba = np.array([r.get("gaba", r.get("mean_gaba", 0.0)) for r in records], dtype=np.float64)
    dopamine = np.array([r.get("dopamine", r.get("dopamine_hunger", 0.0)) for r in records], dtype=np.float64)
    vesicles = np.array([r.get("vesicles", r.get("mean_vesicles", 1.0)) for r in records], dtype=np.float64)
    n_drugs = np.array([len(r.get("drugs", r.get("active_drugs", []))) for r in records], dtype=np.float64)

    # Dynamic velocity
    du = np.gradient(u)
    win = min(25, max(1, len(u) // 50))
    du_smooth = np.convolve(du, np.ones(win) / win, mode="same") if win > 1 else du

    print(f"    --> Total Steps Logged: {len(s):,} | Start Unsat: {int(u[0])} | Best Unsat: {int(best_u[-1])}")
    print(f"    --> Discovered Regimen: {drugs_str} | Status: {summary.get('status', 'RUNNING')}")

    # 1. 3D Flight & State-Space Trajectory
    fig = plt.figure(figsize=(18, 8))
    ax1 = fig.add_subplot(121, projection="3d")
    sc1 = ax1.scatter(pos_x, pos_z, pos_y, c=s, cmap="viridis", s=6, alpha=0.7)
    ax1.plot(pos_x, pos_z, pos_y, color="steelblue", lw=0.6, alpha=0.5)
    ax1.scatter([pos_x[0]], [pos_z[0]], [pos_y[0]], c="forestgreen", s=130, edgecolors="black", label="Start Point")
    ax1.scatter([pos_x[-1]], [pos_z[-1]], [pos_y[-1]], c="crimson", s=130, edgecolors="black", label="End Point")
    if is_solved:
        ax1.scatter([pos_x[-1]], [pos_z[-1]], [pos_y[-1]], marker="*", c="lime", s=400, edgecolors="black", label=f"Attractor Reached ({drugs_str})")
    ax1.set_xlabel("Lateral Search X")
    ax1.set_ylabel("Longitudinal Search Z")
    ax1.set_zlabel("Altitude / Inverted Energy Y")
    ax1.set_title(f"TIMO Drosophila Connectome | 3D Spatial Flight Path\n{model_name[:45]}...")
    ax1.legend(loc="upper right", fontsize=8)
    fig.colorbar(sc1, ax=ax1, shrink=0.6, label="Simulation Step")

    ax2 = fig.add_subplot(122, projection="3d")
    sc2 = ax2.scatter(s, u, du_smooth, c=u, cmap="plasma", s=6, alpha=0.7)
    ax2.plot(s, u, du_smooth, color="royalblue", lw=0.6, alpha=0.5)
    ax2.scatter([s[0]], [u[0]], [du_smooth[0]], c="forestgreen", s=130, edgecolors="black", label="Start Point")
    ax2.scatter([s[-1]], [u[-1]], [du_smooth[-1]], c="crimson", s=130, edgecolors="black", label="End Point")
    if is_solved:
        ax2.scatter([s[-1]], [u[-1]], [du_smooth[-1]], marker="*", c="lime", s=400, edgecolors="black", label=f"Curative Attractor ({tier_str})")
    ax2.set_xlabel("Simulation Step")
    ax2.set_ylabel("Unsatisfied Clauses (Energy)")
    ax2.set_zlabel("Error Velocity d(Unsat)/dt")
    ax2.set_title(f"TIMO Dynamical Phase-Space Descent\nStep x Energy x Velocity")
    ax2.legend(loc="upper right", fontsize=8)
    fig.colorbar(sc2, ax=ax2, shrink=0.6, label="Unsatisfied Clauses")

    fig.tight_layout()
    fig.savefig(run_dir / "plot_3d.png", dpi=130)
    fig.savefig(run_dir / "TIMO_3D_Flight_Trajectory.png", dpi=130)
    plt.close(fig)

    # 2. Timeline
    fig, axes = plt.subplots(3, 1, figsize=(14, 11), sharex=True)
    axes[0].plot(s, u, color="steelblue", lw=0.8, alpha=0.7, label="Unsat Clauses (Current)")
    axes[0].step(s, best_u, color="black", lw=1.5, where="post", label="Best Unsat So Far")
    axes[0].set_ylabel("Unsatisfied Clauses")
    axes[0].set_title(f"TIMO Neuromorphic Optimization Timeline | {model_name} | Regimen: {drugs_str}")
    axes[0].grid(True, linestyle=":", alpha=0.6)
    axes[0].legend(loc="upper right", fontsize=9)

    axes[1].plot(s, gaba, color="darkmagenta", lw=1.0, alpha=0.8, label="GABA Concentration (Inhibition / Punishment)")
    axes[1].plot(s, dopamine, color="darkorange", lw=1.0, alpha=0.8, label="Dopamine Hunger (Drive Signal)")
    axes[1].plot(s, vesicles, color="teal", lw=1.0, alpha=0.8, label="Synaptic Vesicle Availability (Plasticity)")
    axes[1].set_ylabel("Neuromodulator Level")
    axes[1].set_title("Biological Neuromodulation Dynamics (GABAergic Inhibition vs Dopaminergic Drive)")
    axes[1].grid(True, linestyle=":", alpha=0.6)
    axes[1].legend(loc="upper right", fontsize=9)

    axes[2].step(s, n_drugs, color="crimson", lw=1.2, where="post", label="Active Therapeutic Targets (Interventions)")
    axes[2].set_xlabel("Simulation Step")
    axes[2].set_ylabel("Number of Active Targets")
    axes[2].set_ylim(-0.2, max(4.0, float(np.max(n_drugs)) + 0.5))
    axes[2].grid(True, linestyle=":", alpha=0.6)
    axes[2].legend(loc="upper right", fontsize=9)

    fig.tight_layout()
    fig.savefig(run_dir / "plot_timeline.png", dpi=130)
    fig.savefig(run_dir / "TIMO_Timeline.png", dpi=130)
    plt.close(fig)

    # 3. Phase Portrait
    fig, ax = plt.subplots(figsize=(10, 7))
    ax.plot(u, du_smooth, color="lightgray", lw=0.5, zorder=1)
    sc = ax.scatter(u, du_smooth, c=s, cmap="viridis", s=8, zorder=2)
    fig.colorbar(sc, ax=ax, label="Simulation Step")
    ax.scatter([u[0]], [du_smooth[0]], c="forestgreen", s=130, edgecolors="black", zorder=3, label="Start")
    ax.scatter([u[-1]], [du_smooth[-1]], c="crimson", s=130, edgecolors="black", zorder=3, label="End")
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    if is_solved:
        ax.scatter([u[-1]], [du_smooth[-1]], marker="*", c="lime", s=350, edgecolors="black", zorder=4, label=f"Curative Attractor ({drugs_str})")
    ax.set_xlabel("Unsatisfied Clauses (Energy)")
    ax.set_ylabel("Dynamic Rate of Change d(Unsat)/dt")
    ax.set_title(f"TIMO Phase Portrait (Dynamic Velocity vs Energy Barrier)\n{model_name}")
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    fig.savefig(run_dir / "plot_phase.png", dpi=130)
    fig.savefig(run_dir / "TIMO_Phase_Portrait.png", dpi=130)
    plt.close(fig)

    # 4. Latent PCA Manifold
    try:
        X_mat = np.column_stack([s, u, best_u, pos_x, pos_z, pos_y, gaba, dopamine, vesicles, n_drugs, du_smooth])
        X_mean = X_mat.mean(axis=0)
        X_std = X_mat.std(axis=0) + 1e-6
        X_norm = (X_mat - X_mean) / X_std
        U_svd, S_svd, Vt_svd = np.linalg.svd(X_norm, full_matrices=False)
        pca_proj = np.dot(X_norm, Vt_svd[:3].T)

        fig_m = plt.figure(figsize=(11, 8))
        ax_m = fig_m.add_subplot(111, projection="3d")
        sc_m = ax_m.scatter(pca_proj[:, 0], pca_proj[:, 1], pca_proj[:, 2], c=s, cmap="plasma", s=8, alpha=0.7)
        ax_m.plot(pca_proj[:, 0], pca_proj[:, 1], pca_proj[:, 2], color="mediumpurple", lw=0.6, alpha=0.5)
        ax_m.scatter([pca_proj[0, 0]], [pca_proj[0, 1]], [pca_proj[0, 2]], c="forestgreen", s=130, edgecolors="black", label="Start")
        ax_m.scatter([pca_proj[-1, 0]], [pca_proj[-1, 1]], [pca_proj[-1, 2]], c="crimson", s=130, edgecolors="black", label="End")
        if is_solved:
            ax_m.scatter([pca_proj[-1, 0]], [pca_proj[-1, 1]], [pca_proj[-1, 2]], marker="*", c="lime", s=400, edgecolors="black", label=f"Attractor Landing ({drugs_str})")

        ax_m.set_xlabel("Latent PC1 (Primary Connectome Axis)")
        ax_m.set_ylabel("Latent PC2 (Neuromodulatory Gradient)")
        ax_m.set_zlabel("Latent PC3 (Energy Flow)")
        ax_m.set_title(f"TIMO 3D Latent Manifold Projection\nConnectome Search Trajectory through High-Dimensional Space")
        ax_m.legend(loc="upper left", fontsize=9)
        fig_m.colorbar(sc_m, ax=ax_m, shrink=0.7, label="Simulation Step")
        fig_m.tight_layout()
        fig_m.savefig(run_dir / "plot_manifold_3d.png", dpi=130)
        fig_m.savefig(run_dir / "TIMO_Latent_Manifold.png", dpi=130)
        plt.close(fig_m)
    except Exception:
        pass

    print(f"[+] All diagnostic plots successfully generated in:\n    {run_dir}\n")
    return {
        "run_dir": str(run_dir),
        "steps_logged": len(s),
        "initial_unsat": int(u[0]),
        "best_unsat": int(best_u[-1]),
        "status": summary.get("status", "UNKNOWN"),
        "active_drugs": active_drugs,
        "plots_saved": ["plot_3d.png", "plot_timeline.png", "plot_phase.png", "plot_manifold_3d.png"]
    }


def find_latest_run_dir(base_dir: Path) -> Optional[Path]:
    candidates = []
    for d in base_dir.rglob("run_*"):
        if d.is_dir() and ((d / "trajectory.jsonl").exists() or (d / "02_brain_state_timeseries.jsonl").exists()):
            candidates.append(d)
    if not candidates:
        return None
    candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return candidates[0]


def main():
    parser = argparse.ArgumentParser(description="TIMO-v2 Oncology Diagnostic and Flight Trajectory Analysis Utility")
    parser.add_argument("run_dir", nargs="?", default=None, help="Path to run directory containing telemetry logs")
    parser.add_argument("--latest", action="store_true", help="Analyze the most recent run folder automatically")
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    target_dir = None

    if args.latest:
        base_runs = root / "06_Results_and_Telemetry_Logs"
        target_dir = find_latest_run_dir(base_runs)
        if not target_dir:
            print("[ERROR] No recent run directories found in 06_Results_and_Telemetry_Logs")
            sys.exit(1)
    elif args.run_dir:
        target_dir = Path(args.run_dir)
    else:
        # Default to the most recent run
        base_runs = root / "06_Results_and_Telemetry_Logs"
        target_dir = find_latest_run_dir(base_runs)
        if not target_dir:
            print("Usage: python flyfly_oncology/fly_analysis.py <path_to_run_dir>")
            sys.exit(1)

    result = analyze_and_plot_run(target_dir)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
