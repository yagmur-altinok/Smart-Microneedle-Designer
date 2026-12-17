from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit, minimize

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
OUT = BASE / "outputs"
OUT.mkdir(exist_ok=True)


def cone_volume_cm3(height_um, base_diameter_um):
    """Ideal conical volume; dimensions are supplied in micrometres."""
    h_cm = np.asarray(height_um, dtype=float) * 1e-4
    r_cm = (np.asarray(base_diameter_um, dtype=float) / 2.0) * 1e-4
    return (np.pi / 3.0) * r_cm**2 * h_cm


def mechanical_model(x, intercept, beta_diameter, beta_height):
    """Exploratory linear fit to Ando et al. (2024) fracture-force observations."""
    diameter, height = x
    return intercept + beta_diameter * diameter + beta_height * height


def estimate_drug_mass_mg(array_volume_cm3, density_g_cm3, drug_mass_fraction):
    """Theoretical drug mass (mg) = volume (cm3) * density (g/cm3)
    * drug mass fraction * 1000 mg/g.
    """
    if density_g_cm3 is None:
        return np.nan
    if density_g_cm3 <= 0 or not 0 <= drug_mass_fraction <= 1:
        raise ValueError("Density must be > 0 and drug mass fraction must be between 0 and 1.")
    return float(array_volume_cm3) * float(density_g_cm3) * float(drug_mass_fraction) * 1000.0


def create_drug_loading_sensitivity(array_volume_cm3):
    """Show loading sensitivity using a literature-reported pure-PVA density range.

    The 1.19-1.31 g/cm3 values are reference densities for PVA material,
    NOT measured densities of the final drug-loaded dry microneedle formulation.
    A formulation-specific density must be measured to claim absolute loading.
    """
    density_scenarios = [1.19, 1.25, 1.31]  # g/cm3; pure-PVA reference range
    formulation_scenarios = [
        (0.0375, "Ando lidocaine 3.75% w/w"),
        (0.0750, "Ando lidocaine 7.5% w/w"),
        (0.1500, "Ando lidocaine 15% w/w"),
        (0.3500, "Bian formulation 35% w/w; separate literature formulation"),
    ]
    rows = []
    for density in density_scenarios:
        for fraction, label in formulation_scenarios:
            rows.append({
                "assumed_density_g_cm3": density,
                "drug_mass_fraction": fraction,
                "formulation_scenario": label,
                "array_volume_cm3": array_volume_cm3,
                "theoretical_drug_mass_mg": estimate_drug_mass_mg(
                    array_volume_cm3, density, fraction
                ),
                "density_basis": "Pure-PVA reference density proxy; not measured dry drug-loaded formulation density",
                "note": "Sensitivity estimate only. Final formulation density was not reported/measured; do not interpret as experimentally established drug loading."
            })
    return pd.DataFrame(rows)



def fit_linear_parameters(diameter, height, force):
    """Fit the same linear geometry-force model with scipy curve_fit."""
    x = np.vstack([np.asarray(diameter, float), np.asarray(height, float)])
    params, _ = curve_fit(mechanical_model, x, np.asarray(force, float),
                          p0=[0.0, 0.001, 0.0], maxfev=10000)
    return params


def run_loocv_validation(fit):
    """Compare LOOCV for diameter-only and diameter+height linear models.

    The two-predictor model matches the model used by the optimizer. With only
    five observations, each LOOCV fold has four training observations for
    three coefficients, so its performance estimate is highly uncertain.
    """
    d = fit["base_diameter_um"].to_numpy(float)
    h = fit["height_um"].to_numpy(float)
    y = fit["fracture_force_n_per_needle"].to_numpy(float)
    ids = fit["model"].to_numpy()
    rows, summaries = [], []

    for model_name in ["Diameter only (linear)", "Diameter + height (linear; optimizer model)"]:
        pred = np.full(len(y), np.nan)
        for i in range(len(y)):
            mask = np.arange(len(y)) != i
            if model_name == "Diameter only (linear)":
                coef = np.polyfit(d[mask], y[mask], 1)
                pred[i] = float(np.polyval(coef, d[i]))
            else:
                # Least squares on [intercept, diameter, height]. Four training
                # points for three coefficients: computable, but small-sample.
                x_train = np.column_stack([np.ones(mask.sum()), d[mask], h[mask]])
                coef, *_ = np.linalg.lstsq(x_train, y[mask], rcond=None)
                pred[i] = float(np.array([1.0, d[i], h[i]]) @ coef)

        residual = y - pred
        mae = float(np.mean(np.abs(residual)))
        rmse = float(np.sqrt(np.mean(residual ** 2)))
        denom = float(np.sum((y - np.mean(y)) ** 2))
        q2 = float(1 - np.sum(residual ** 2) / denom) if denom > 0 else np.nan
        summaries.append({
            "model": model_name,
            "n": len(y),
            "LOOCV_MAE_N_per_needle": mae,
            "LOOCV_RMSE_N_per_needle": rmse,
            "LOOCV_Q2": q2,
            "note": "Only five comparable observations. Two-predictor folds use four points for three coefficients; all LOOCV metrics are highly uncertain."
        })
        for i in range(len(y)):
            rows.append({
                "model": model_name,
                "study_model_id": ids[i],
                "observed_force_N_per_needle": y[i],
                "LOOCV_predicted_force_N_per_needle": pred[i],
                "residual_observed_minus_predicted": residual[i],
            })

    summary = pd.DataFrame(summaries)
    summary.to_csv(OUT / "model_validation_summary.csv", index=False)
    pred_df = pd.DataFrame(rows)
    pred_df.to_csv(OUT / "loocv_predictions_and_residuals.csv", index=False)

    plt.figure(figsize=(9, 5))
    for model_name, group in pred_df.groupby("model"):
        plt.plot(group["study_model_id"], group["residual_observed_minus_predicted"],
                 marker="o", label=model_name)
    plt.axhline(0, color="black", linewidth=1)
    plt.xlabel("Ando model")
    plt.ylabel("LOOCV residual (N/needle)")
    plt.title("LOOCV Residual Comparison")
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(OUT / "loocv_residual_plot.png", dpi=300)
    plt.close()
    return summary


def create_mechanical_comparison(supplementary):
    """Export actual compression records separately from fracture-force records.

    A fracture force measured using a compression-test apparatus is still a
    fracture-force outcome, so records explicitly containing "fracture" are
    excluded from this compression-only comparison.
    """
    measurement = supplementary["measurement_type"].astype(str)
    is_compression = measurement.str.contains("compression", case=False, na=False)
    is_fracture = measurement.str.contains("fracture", case=False, na=False)
    comp = supplementary[is_compression & ~is_fracture].copy()
    comp.to_csv(OUT / "compression_literature_comparison.csv", index=False)

    # Plot only records with numeric per-needle compression values. Keep
    # qualitative records in the CSV, but do not invent or impute a force.
    plot_comp = comp.copy()
    plot_comp["force_n_per_needle"] = pd.to_numeric(
        plot_comp["force_n_per_needle"], errors="coerce"
    )
    plot_comp = plot_comp.dropna(subset=["force_n_per_needle"])
    if not plot_comp.empty:
        fig, ax = plt.subplots(figsize=(11, 6))
        labels = plot_comp["study"].astype(str)
        vals = plot_comp["force_n_per_needle"].astype(float)
        ax.scatter(range(len(plot_comp)), vals, s=85)
        ax.set_xticks(range(len(plot_comp)))
        ax.set_xticklabels(labels, rotation=25, ha="right")
        ax.set_ylabel("Reported compression-related force (N/needle)")
        ax.set_title("Supplementary Compression Measurements", pad=14)
        # Place the methodological caution in a dedicated figure-level band
        # above the axes so it cannot hide any study datapoint.
        fig.text(
            0.5, 0.925,
            "Descriptive comparison only: formulations, geometries and test protocols differ; "
            "values are not directly comparable or pooled with fracture-force data.",
            ha="center", va="center", fontsize=9, wrap=True,
            bbox={"boxstyle": "round,pad=0.45", "facecolor": "white", "alpha": 0.95}
        )
        fig.tight_layout(rect=[0, 0, 1, 0.88])
        fig.savefig(OUT / "supplementary_compression_comparison.png", dpi=300)
        plt.close(fig)
    return comp


def run_continuous_optimization(params, minimum_force, needle_count, density=None, drug_fraction=None):
    """Run SLSQP from several starting designs and retain the best feasible result."""
    h_min, h_max = 570.0, 1133.0
    d_min, d_max = 139.0, 310.0

    def objective(x):
        height, diameter = x
        volume = float(cone_volume_cm3(height, diameter)) * needle_count
        if density is not None and drug_fraction is not None:
            return -estimate_drug_mass_mg(volume, density, drug_fraction)
        return -volume

    def predicted_force(x):
        height, diameter = x
        return float(mechanical_model((diameter, height), *params))

    constraints = [
        {"type": "ineq", "fun": lambda x: predicted_force(x) - minimum_force},
        {"type": "ineq", "fun": lambda x: (x[0] / x[1]) - 1.8},
        {"type": "ineq", "fun": lambda x: 4.1 - (x[0] / x[1])},
    ]
    starting_points = [
        (851.0, 299.0),
        (570.0, 139.0),
        (570.0, 310.0),
        (1133.0, 139.0),
        (1133.0, 310.0),
        (850.0, 220.0),
    ]
    run_rows = []
    successful = []
    for start_h, start_d in starting_points:
        result = minimize(
            objective,
            x0=np.array([start_h, start_d], dtype=float),
            method="SLSQP",
            bounds=[(h_min, h_max), (d_min, d_max)],
            constraints=constraints,
            options={"maxiter": 1000, "ftol": 1e-12},
        )
        h, d = result.x
        force = predicted_force(result.x)
        feasible = (result.success and force >= minimum_force - 1e-7
                    and 1.8 - 1e-7 <= h / d <= 4.1 + 1e-7
                    and h_min - 1e-7 <= h <= h_max + 1e-7
                    and d_min - 1e-7 <= d <= d_max + 1e-7)
        run_rows.append({
            "starting_height_um": start_h,
            "starting_base_diameter_um": start_d,
            "optimizer_success": bool(result.success),
            "feasible": bool(feasible),
            "optimized_height_um": float(h),
            "optimized_base_diameter_um": float(d),
            "predicted_fracture_force_N_per_needle": float(force),
            "objective_value": float(-result.fun),
            "optimizer_message": str(result.message),
        })
        if feasible:
            successful.append(result)

    pd.DataFrame(run_rows).to_csv(OUT / "optimization_multistart_checks.csv", index=False)
    if not successful:
        raise RuntimeError("No feasible optimization result was found from the tested starting points.")
    best = max(successful, key=lambda r: -float(r.fun))
    height_opt, diameter_opt = best.x
    force_opt = predicted_force(best.x)
    aspect_ratio = height_opt / diameter_opt
    single_volume = float(cone_volume_cm3(height_opt, diameter_opt))
    array_volume = single_volume * needle_count
    return {
        "optimization_method": "SLSQP multi-start (6 initial designs)",
        "height_um": height_opt,
        "base_diameter_um": diameter_opt,
        "base_radius_um": diameter_opt / 2.0,
        "aspect_ratio": aspect_ratio,
        "needles_per_patch_assumed": needle_count,
        "single_needle_volume_cm3": single_volume,
        "array_volume_cm3": array_volume,
        "predicted_fracture_force_n_per_needle": force_opt,
        "minimum_force_constraint_n_per_needle": minimum_force,
        "optimization_success": bool(best.success),
        "optimizer_message": str(best.message),
        "interpretation": "Preliminary model-based candidate; multi-start tested; requires experimental validation.",
    }


def create_design_comparison_outputs(params, threshold, needle_count, density, drug_fraction):
    """Compare candidate geometries using the exploratory mechanical fit.

    Density is the selected working reference value (1.25 g/cm3), not a
    measured density of the final drug-loaded dry formulation.
    """
    heights = np.linspace(570.0, 1133.0, 70)
    diameters = np.linspace(139.0, 310.0, 70)
    rows = []
    for h in heights:
        for d in diameters:
            ar = h / d
            if 1.8 <= ar <= 4.1:
                volume = float(cone_volume_cm3(h, d)) * needle_count
                force = float(mechanical_model((d, h), *params))
                mass = estimate_drug_mass_mg(volume, density, drug_fraction)
                rows.append({
                    "height_um": h,
                    "base_diameter_um": d,
                    "aspect_ratio": ar,
                    "array_volume_cm3": volume,
                    "predicted_fracture_force_N_per_needle": force,
                    "meets_assumed_force_threshold": force >= threshold,
                    "assumed_density_g_cm3": density,
                    "assumed_drug_mass_fraction": drug_fraction,
                    "density_basis": "Pure-PVA reference density proxy; not measured final formulation density",
                    "theoretical_drug_mass_mg": mass,
                })
    grid = pd.DataFrame(rows)
    grid.to_csv(OUT / "design_comparison_grid.csv", index=False)

    # Trade-off scatter: each point is a candidate geometry; feasible points
    # satisfy the configured exploratory force threshold.
    plt.figure(figsize=(9, 6))
    feasible = grid[grid["meets_assumed_force_threshold"]]
    infeasible = grid[~grid["meets_assumed_force_threshold"]]
    if not infeasible.empty:
        plt.scatter(infeasible["theoretical_drug_mass_mg"],
                    infeasible["predicted_fracture_force_N_per_needle"],
                    s=12, alpha=0.35, label="Below assumed force threshold")
    if not feasible.empty:
        plt.scatter(feasible["theoretical_drug_mass_mg"],
                    feasible["predicted_fracture_force_N_per_needle"],
                    s=14, alpha=0.55, label="Meets assumed force threshold")
    plt.axhline(threshold, linestyle="--", label=f"Assumed threshold = {threshold:.2f} N/needle")
    plt.xlabel("Theoretical drug mass per array (mg; assumed formulation)")
    plt.ylabel("Predicted fracture force (N/needle)")
    plt.title("Design Trade-off: Theoretical Drug Loading vs Mechanical Strength")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT / "design_tradeoff_drug_loading_vs_strength.png", dpi=300)
    plt.close()

    # Geometry map: colour represents theoretical drug mass; contours show
    # predicted fracture force. These are model estimates, not measurements.
    pivot = grid.pivot_table(index="height_um", columns="base_diameter_um",
                             values="theoretical_drug_mass_mg")
    plt.figure(figsize=(9, 6))
    mesh = plt.contourf(pivot.columns, pivot.index, pivot.values, levels=18)
    plt.colorbar(mesh, label="Theoretical drug mass (mg; assumed formulation)")
    plt.xlabel("Base diameter (µm)")
    plt.ylabel("Needle height (µm)")
    plt.title("Geometry Comparison: Theoretical Drug Loading")
    plt.tight_layout()
    plt.savefig(OUT / "design_geometry_drug_loading_map.png", dpi=300)
    plt.close()

    return grid


def main():
    with open(BASE / "config.json", encoding="utf-8") as f:
        cfg = json.load(f)

    geo = pd.read_csv(DATA / "ando_2024_geometry_mechanics.csv")
    lid = pd.read_csv(DATA / "ando_2024_lidocaine_effect.csv")
    bian = pd.read_csv(DATA / "bian_2025_lidocaine_loading.csv")
    supplementary = pd.read_csv(DATA / "supplementary_literature_mechanics.csv")

    # Preserve every reviewed source in a separate registry. Only the five
    # comparable Ando observations are used for the primary fracture regression.
    supplementary.to_csv(OUT / "supplementary_literature_mechanics_reviewed.csv", index=False)
    literature_status = pd.DataFrame([
        {"study": "Ando et al. (2024)", "status": "Primary mechanical regression dataset", "use": "Conical PVA; fracture force per needle; five non-missing observations from models 1-6."},
        {"study": "Abdelghany et al. (2019)", "status": "PVA/conical supplementary comparison", "use": "Conical PVA; 900 µm height, 300 µm base diameter; 0.264 N/needle compression endurance at 32 N array load for 30 s; not fracture force."},
        {"study": "Yan et al. (2021)", "status": "PVA-blend supplementary comparison", "use": "Conical CMC/PVA; single-needle compression breaking-force values; blend composition differs from neat PVA."},
        {"study": "Rojas et al. (2022)", "status": "PVA formulation background", "use": "Silk fibroin/PVA pyramidal arrays; insertion/compression application forces, no comparable single-needle fracture value extracted."},
        {"study": "Jia et al. (2025)", "status": "Supplementary fracture comparison", "use": "UV-curable resin conical/staggered needles; single-needle fracture forces; not PVA."},
        {"study": "Jin et al. (2025)", "status": "Supplementary mechanical comparison", "use": "Pyramidal PVP/PVA; F6 maximum compression strength; not pooled with conical PVA."},
        {"study": "Yang & Hahn (2026)", "status": "Supplementary fracture comparison", "use": "ETPTA nanoporous conical polymer needles; fracture force per needle; not PVA."},
        {"study": "Panchal et al. (2026)", "status": "Supplementary fracture comparison", "use": "HA/PETOX/L-arginine dissolving needles; 3.47 N/needle; not PVA."},
        {"study": "Cheng et al. (2027)", "status": "Supplementary mechanical comparison", "use": "Conical PVA; axial compression force at 0.3 mm displacement; not fracture force."},
        {"study": "Han et al. (2007)", "status": "Background only", "use": "Polycarbonate microneedles; no comparable mechanical force value extracted."},
        {"study": "Le Thanh et al. (2014)", "status": "Supplementary fracture comparison", "use": "Hollow SU-8 pyramidal/traditional needles; single-needle tip fracture values; not PVA or conical dissolving MNs."},
    ])
    literature_status.to_csv(OUT / "literature_data_status.csv", index=False)

    # Geometry calculations for each measured Ando model.
    geo["single_needle_volume_cm3"] = cone_volume_cm3(
        geo["height_um"], geo["base_diameter_um"]
    )
    geo["array_volume_cm3"] = (
        geo["single_needle_volume_cm3"] * geo["needles_per_patch"]
    )
    geo.to_csv(OUT / "ando_geometry_with_volumes.csv", index=False)

    # Fit only models 1-6. They share the same array size (121 needles/patch).
    fit = geo[
        (geo["model"] <= 6)
        & geo["fracture_force_n_per_needle"].notna()
    ].copy()

    if len(fit) < 4:
        raise ValueError("Not enough comparable Ando observations for exploratory fitting.")

    xdata = np.vstack([
        fit["base_diameter_um"].to_numpy(dtype=float),
        fit["height_um"].to_numpy(dtype=float),
    ])
    ydata = fit["fracture_force_n_per_needle"].to_numpy(dtype=float)

    params, _ = curve_fit(
        mechanical_model,
        xdata,
        ydata,
        p0=[0.0, 0.001, 0.0],
        maxfev=10000,
    )
    fitted = mechanical_model(xdata, *params)
    ss_res = np.sum((ydata - fitted) ** 2)
    ss_tot = np.sum((ydata - np.mean(ydata)) ** 2)
    r_squared = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan

    pd.DataFrame([{
        "intercept": params[0],
        "beta_base_diameter": params[1],
        "beta_height": params[2],
        "training_r_squared": r_squared,
        "n_observations": len(fit),
        "note": "Exploratory fit on a small dataset; not an independently validated predictor.",
    }]).to_csv(OUT / "exploratory_mechanical_fit.csv", index=False)

    validation_summary = run_loocv_validation(fit)
    compression_comparison = create_mechanical_comparison(supplementary)

    # Discrete screening among measured geometries only.
    threshold = float(cfg["minimum_fracture_force_n_per_needle"])
    density = float(cfg["formulation_density_g_per_cm3"])
    base_drug_fraction = float(cfg["drug_mass_fraction"])
    design_grid = create_design_comparison_outputs(
        params=params,
        threshold=threshold,
        needle_count=121,
        density=density,
        drug_fraction=base_drug_fraction,
    )

    candidates = geo.dropna(
        subset=["fracture_force_n_per_needle"]
    ).copy()
    candidates["meets_threshold"] = (
        candidates["fracture_force_n_per_needle"] >= threshold
    )
    candidates.to_csv(OUT / "measured_design_screening.csv", index=False)

    feasible = candidates[candidates["meets_threshold"]]
    if not feasible.empty:
        best_measured = feasible.sort_values(
            "array_volume_cm3", ascending=False
        ).iloc[0]
        pd.DataFrame([best_measured]).to_csv(
            OUT / "best_measured_candidate.csv", index=False
        )

    # Continuous optimization uses a 121-needle array, matching Ando models 1-6.
    optimized = run_continuous_optimization(
        params=params,
        minimum_force=threshold,
        needle_count=121,
        density=density,
        drug_fraction=base_drug_fraction,
    )
    optimized_df = pd.DataFrame([optimized])

    theoretical_mass = estimate_drug_mass_mg(
        optimized["array_volume_cm3"], density, base_drug_fraction
    )
    sensitivity = create_drug_loading_sensitivity(optimized["array_volume_cm3"])
    sensitivity.to_csv(OUT / "drug_loading_sensitivity.csv", index=False)
    optimized_df["theoretical_drug_mass_mg"] = theoretical_mass
    optimized_df.to_csv(OUT / "optimized_design_candidate.csv", index=False)

    # Keep the two literature sources separate.
    lid.to_csv(OUT / "ando_lidocaine_reference.csv", index=False)
    bian.to_csv(OUT / "bian_lidocaine_reference.csv", index=False)

    # Plot 1: measured Ando geometry/mechanics.
    plot_data = geo.dropna(
        subset=["fracture_force_n_per_needle"]
    )
    plt.figure(figsize=(8, 5))
    plt.scatter(
        plot_data["array_volume_cm3"],
        plot_data["fracture_force_n_per_needle"],
        label="Measured Ando models",
    )
    for _, row in plot_data.iterrows():
        plt.annotate(
            f"Model {int(row['model'])}",
            (row["array_volume_cm3"], row["fracture_force_n_per_needle"]),
            xytext=(5, 5),
            textcoords="offset points",
        )
    plt.axhline(
        threshold,
        linestyle="--",
        label=f"Screening threshold {threshold:.2f} N/needle",
    )
    plt.xlabel("Calculated array volume (cm³)")
    plt.ylabel("Reported fracture force (N/needle)")
    plt.title("Ando et al. (2024): Measured Geometry and Mechanical Data")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT / "geometry_vs_fracture_force.png", dpi=300)
    plt.close()

    # Plot 2: approximate lidocaine effect from graph-read values.
    plt.figure(figsize=(8, 5))
    plt.plot(
        lid["lidocaine_w_w_percent"],
        lid["fracture_force_n_per_needle"],
        marker="o",
    )
    plt.xlabel("Lidocaine concentration (% w/w)")
    plt.ylabel("Approximate fracture force (N/needle)")
    plt.title("Approximate Lidocaine Effect - Ando et al. (2024)")
    plt.tight_layout()
    plt.savefig(OUT / "ando_lidocaine_effect.png", dpi=300)
    plt.close()

    # Plot 3: optimized continuous candidate vs measured Ando models.
    plt.figure(figsize=(8, 5))
    plt.scatter(
        plot_data["array_volume_cm3"],
        plot_data["fracture_force_n_per_needle"],
        label="Measured Ando models",
    )
    plt.scatter(
        optimized["array_volume_cm3"],
        optimized["predicted_fracture_force_n_per_needle"],
        marker="*",
        s=220,
        label="Optimized model-based candidate",
    )
    plt.axhline(threshold, linestyle="--", label="Minimum force constraint")
    plt.xlabel("Calculated array volume (cm³)")
    plt.ylabel("Fracture force (N/needle)")
    plt.title("Preliminary Constrained Design Optimization")
    plt.legend()
    plt.tight_layout()
    plt.savefig(OUT / "optimization_candidate.png", dpi=300)
    plt.close()

    # Static Matplotlib dashboard requested in the proposal (not interactive).
    dashboard, axes = plt.subplots(2, 2, figsize=(14, 10))
    ax = axes[0, 0]
    ax.scatter(plot_data["base_diameter_um"], plot_data["height_um"], s=65)
    ax.scatter(optimized["base_diameter_um"], optimized["height_um"],
               marker="*", s=220, label="Optimized candidate")
    ax.set(xlabel="Base diameter (µm)", ylabel="Height (µm)", title="Needle Geometry")
    ax.legend()

    ax = axes[0, 1]
    fractions = [0.0375, 0.075, 0.15, 0.35]
    labels = ["Ando 3.75%", "Ando 7.5%", "Ando 15%", "Bian 35%*\n(theoretical)"]
    masses = [estimate_drug_mass_mg(optimized["array_volume_cm3"], density, f)
              for f in fractions]
    ax.bar(labels, masses)
    ax.set(ylabel="Theoretical drug mass (mg)",
           title=f"Loading Scenarios (density = {density:.2f} g/cm³)")
    ax.tick_params(axis="x", rotation=12)

    ax = axes[1, 0]
    ax.scatter(plot_data["array_volume_cm3"],
               plot_data["fracture_force_n_per_needle"], label="Measured Ando data")
    ax.scatter(optimized["array_volume_cm3"],
               optimized["predicted_fracture_force_n_per_needle"],
               marker="*", s=220, label="Optimized prediction")
    ax.axhline(threshold, linestyle="--", label=f"Screening threshold = {threshold:.2f} N")
    ax.set(xlabel="Array volume (cm³)", ylabel="Fracture force (N/needle)",
           title="Mechanical Performance")
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ax.axis("off")
    summary_text = (
        "OPTIMIZED DESIGN SUMMARY\n\n"
        f"Height: {optimized['height_um']:.1f} µm\n"
        f"Base diameter: {optimized['base_diameter_um']:.1f} µm\n"
        f"Needles per array: {optimized['needles_per_patch_assumed']}\n"
        f"Predicted fracture force: {optimized['predicted_fracture_force_n_per_needle']:.3f} N/needle\n"
        f"Theoretical loading (15% scenario): {theoretical_mass:.4f} mg\n\n"
        "Bian 35% bar: theoretical scenario applied to this geometry; not Bian's measured loading.\n"
        "Bian formulation is separate from Ando and not directly equivalent.\n"
        "Density = 1.25 g/cm3 working pure-PVA reference; final formulation density unmeasured.\n"
        "Mechanical prediction is exploratory (n=5 comparable observations)."
    )
    ax.text(0.02, 0.98, summary_text, va="top", ha="left", fontsize=10,
            bbox={"boxstyle": "round,pad=0.6", "facecolor": "white", "alpha": 0.8})
    dashboard.suptitle("Smart Microneedle Designer – Results Dashboard", fontsize=16)
    dashboard.tight_layout(rect=[0, 0, 1, 0.96])
    dashboard.savefig(OUT / "proposal_results_overview.png", dpi=300)
    plt.close(dashboard)

    print("\nCONTINUOUS OPTIMIZATION COMPLETED")
    print(f"Method: {optimized['optimization_method']}")
    print(f"Optimized height: {optimized['height_um']:.2f} µm")
    print(f"Optimized base diameter: {optimized['base_diameter_um']:.2f} µm")
    print(f"Optimized aspect ratio: {optimized['aspect_ratio']:.3f}")
    print(
        "Predicted fracture force: "
        f"{optimized['predicted_fracture_force_n_per_needle']:.4f} N/needle"
    )
    print(f"Array volume (121 needles): {optimized['array_volume_cm3']:.6e} cm³")
    print(f"Theoretical drug mass (15% scenario): {theoretical_mass:.4f} mg")
    print("Drug loading equation: mass (mg) = array volume (cm3) x density (g/cm3) x drug mass fraction x 1000.")
    print(f"Working density assumption: {density:.2f} g/cm3 (pure-PVA reference value; final formulation density not measured).")
    print("Design comparison plots and grid saved in outputs folder.")
    print("LOOCV comparison (diameter-only and optimizer model) saved; interpret cautiously because n=5.")
    print("Six-start optimization checks saved: optimization_multistart_checks.csv")
    print(f"Separate compression records retained (fracture outcomes excluded): {len(compression_comparison)}")
    print("Proposal overview figure saved: proposal_results_overview.png")

    print("\nAll outputs saved in:", OUT)
    print("Scientific caution: this is a preliminary model-based candidate, not a validated optimum.")
    print("The regression still uses only five comparable Ando fracture-force observations (models 1-6).")
    print("All reviewed literature records are saved separately; incompatible force/geometry data are not pooled.")
    print("The force threshold is a configurable project assumption, not a clinical standard.")
    print("Bian formulation/loading data remain separate from Ando mechanical data.")
    print("Drug loading values are theoretical scenario estimates; selected density is a working reference assumption, not a measured final-formulation density.")


if __name__ == "__main__":
    main()
