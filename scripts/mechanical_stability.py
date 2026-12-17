"""
Module 3: Mechanical Stability Estimation for Conical Dissolving Microneedles (PVA)
Author: Ayhan Avcı (Group 2 - Smart Microneedle Designer)

Description:
    1. Loads literature-derived experimental compression/fracture force data
       from 'data/pva_mechanical_literature_data.csv' (Ando et al., 2024).
    2. Fits mathematical models using scipy.optimize.curve_fit (2D power-law)
       and numpy.polyfit (aspect-ratio polynomial).
    3. Evaluates model accuracy (R^2 and RMSE) against experimental data.
    4. Provides stability check functions for Module 4 (Design Optimization)
       and writes summary outputs to the 'results/' directory.
"""

import csv
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit


# Proje kök dizinini otomatik bul
PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_FILE = PROJECT_ROOT / "data" / "pva_mechanical_literature_data.csv"
RESULTS_DIR = PROJECT_ROOT / "results"

# İnsan derisini delmek için gereken minimum kuvvet eşiği (Park et al., 2005)
MIN_INSERTION_FORCE_N = 0.058


def load_experimental_data(csv_path=DATA_FILE):
    """
    Literatür CSV dosyasından deneysel yarıçap (um), yükseklik (um),
    en-boy oranı (h/d) ve kırılma kuvveti (N/iğne) verilerini NumPy dizisi olarak okur.
    """
    model_ids, radii, heights, aspect_ratios, forces = [], [], [], [], []

    with open(csv_path, mode="r", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        for row in reader:
            model_ids.append(row["model_id"])
            radii.append(float(row["actual_base_radius_um"]))
            heights.append(float(row["actual_height_um"]))
            aspect_ratios.append(float(row["aspect_ratio_h_d"]))
            forces.append(float(row["fracture_force_N"]))

    return (
        model_ids,
        np.array(radii, dtype=float),
        np.array(heights, dtype=float),
        np.array(aspect_ratios, dtype=float),
        np.array(forces, dtype=float),
    )


def power_law_fracture_model(geometry, a, b, c):
    """
    Fiziksel kırılma/burkulma modeli: F_pred(r, h) = a * (r^b) * (h^-c)
    - Taban yarıçapı (r) büyüdükçe kırılma dayanımı artar.
    - İğne yüksekliği (h) uzadıkça burkulma (buckling) nedeniyle dayanım düşer.
    """
    r, h = geometry
    return a * (r ** b) * (h ** (-c))


def fit_mechanical_models(r_data, h_data, f_data):
    """
    Deneysel verilere SciPy curve_fit ve NumPy polyfit modellerini uydurur.
    """
    # 1. SciPy curve_fit: İki değişkenli (r, h) güç yasası modeli
    initial_guess = [0.05, 1.0, 0.5]
    popt, _ = curve_fit(
        power_law_fracture_model,
        (r_data, h_data),
        f_data,
        p0=initial_guess,
        maxfev=20000,
    )

    # 2. NumPy polyfit: En-boy oranı (aspect_ratio = h / (2*r)) bazlı 2. derece polinom
    aspect_ratio = h_data / (2.0 * r_data)
    poly_coeffs = np.polyfit(aspect_ratio, f_data, deg=2)

    return popt, poly_coeffs


def evaluate_model_accuracy(y_true, y_pred):
    """
    Deneysel ölçümler ile model tahminleri arasındaki R^2 ve RMSE değerlerini hesaplar.
    """
    residuals = y_true - y_pred
    rmse = float(np.sqrt(np.mean(residuals ** 2)))
    ss_res = float(np.sum(residuals ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    r_squared = 1.0 - (ss_res / ss_tot)
    return r_squared, rmse


# Modül yüklendiğinde veriyi okuyup modeli eğit
MODEL_IDS, EXP_R_UM, EXP_H_UM, EXP_AR, EXP_FORCE_N = load_experimental_data()
FITTED_PARAMS, POLY_COEFFS = fit_mechanical_models(EXP_R_UM, EXP_H_UM, EXP_FORCE_N)


def predict_fracture_force(r_um, h_um):
    """
    Verilen taban yarıçapı (r_um) ve yükseklik (h_um) için kırılma kuvvetini (N) tahmin eder.
    """
    return power_law_fracture_model((r_um, h_um), *FITTED_PARAMS)


def is_mechanically_stable(r_um, h_um, min_force_N=MIN_INSERTION_FORCE_N, safety_factor=1.5):
    """
    Aday mikroiğne geometrisinin güvenlik katsayısı dahil minimum deri delme kuvvetini
    karşılayıp karşılamadığını (True/False) döndürür.
    """
    predicted_force = predict_fracture_force(r_um, h_um)
    required_force = min_force_N * safety_factor
    return predicted_force >= required_force


def export_results():
    """
    Model tahminlerini ve hata analizini 'results/' klasörüne kaydeder.
    """
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Deneysel veri vs. Model tahmini karşılaştırma tablosu (CSV)
    exp_pred = predict_fracture_force(EXP_R_UM, EXP_H_UM)
    r2_curve, rmse_curve = evaluate_model_accuracy(EXP_FORCE_N, exp_pred)

    poly_pred = np.polyval(POLY_COEFFS, EXP_AR)
    r2_poly, rmse_poly = evaluate_model_accuracy(EXP_FORCE_N, poly_pred)

    comparison_csv = RESULTS_DIR / "mechanical_stability_validation.csv"
    with open(comparison_csv, mode="w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "model_id", "radius_um", "height_um", "aspect_ratio",
            "experimental_force_N", "predicted_force_N", "abs_error_N", "is_safe_SF1_5"
        ])
        for m_id, r, h, ar, f_exp, f_hat in zip(
            MODEL_IDS, EXP_R_UM, EXP_H_UM, EXP_AR, EXP_FORCE_N, exp_pred
        ):
            safe_flag = bool(is_mechanically_stable(r, h))
            writer.writerow([
                m_id, f"{r:.1f}", f"{h:.1f}", f"{ar:.2f}",
                f"{f_exp:.4f}", f"{f_hat:.4f}", f"{abs(f_exp - f_hat):.4f}", safe_flag
            ])

    # 2. Özet rapor dosyası (TXT)
    a_opt, b_opt, c_opt = FITTED_PARAMS
    summary_txt = RESULTS_DIR / "mechanical_model_summary.txt"
    with open(summary_txt, mode="w", encoding="utf-8") as f:
        f.write("=== Smart Microneedle Designer - Module 3 Summary ===\n")
        f.write("Data Source: Ando et al. (2024), Pharmaceutics 16(2), 200\n")
        f.write(f"Minimum Insertion Threshold: {MIN_INSERTION_FORCE_N:.3f} N/needle (Park et al., 2005)\n")
        f.write("Safety Factor Applied: 1.5x (Required Force >= 0.0870 N/needle)\n\n")
        f.write("1) SciPy Power-Law Model: F(r, h) = a * (r^b) * (h^-c)\n")
        f.write(f"   Fitted Equation: F(r, h) = {a_opt:.6f} * r^({b_opt:.4f}) * h^(-{c_opt:.4f})\n")
        f.write(f"   Validation Metrics -> R^2 = {r2_curve:.4f}, RMSE = {rmse_curve:.5f} N\n\n")
        f.write("2) NumPy Aspect-Ratio Polynomial (deg=2):\n")
        f.write(f"   Coefficients (c2, c1, c0): {POLY_COEFFS[0]:.5f}, {POLY_COEFFS[1]:.5f}, {POLY_COEFFS[2]:.5f}\n")
        f.write(f"   Validation Metrics -> R^2 = {r2_poly:.4f}, RMSE = {rmse_poly:.5f} N\n")

    print("Sonuclar basariyla olusturuldu:")
    print(f" - {comparison_csv}")
    print(f" - {summary_txt}")


if __name__ == "__main__":
    export_results()
