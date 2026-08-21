import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    import scienceplots  # noqa: F401
    plt.style.use(["science", "no-latex"])
except ImportError:
    plt.style.use("default")


def densidade(x, alcali):
    coeficientes = {
        "Li": [6.18793772e-07, -3.04058495e-04, 2.23906107e-02, 1.80030307e00],
        "Na": [8.33611568e-07, -2.88919294e-04, 2.43912427e-02, 1.83140165e00],
        "K": [1.77578300e-07, -1.83696646e-04, 1.82281942e-02, 1.87344349e00],
    }
    a, b, c, d = coeficientes[alcali]
    return a * x**3 + b * x**2 + c * x + d


def n4(x, alcali):
    coeficientes = {
        "Li": [7.82512559e-10, 2.27945471e-08, -1.77575849e-05, 8.35415575e-04, 2.22664898e-03, 2.77330913e-02],
        "Na": [5.82587347e-11, 1.62096311e-07, -2.50707319e-05, 8.83693691e-04, 4.16157503e-03, 2.61344405e-02],
        "K": [-4.14295035e-09, 1.10286430e-06, -9.90364256e-05, 3.33358962e-03, -2.89849116e-02, 1.42540137e-01],
    }
    a, b, c, d, e, f = coeficientes[alcali]
    return a * x**5 + b * x**4 + c * x**3 + d * x**2 + e * x + f


def calcular_colunas(x, alcali):
    massas = {"Na": 22.989, "Li": 6.941, "K": 39.0983}
    raios = {"Na": 2.37, "Li": 1.94, "K": 2.90}
    energias = {"Na": 962, "Li": 1372, "K": 493}

    molar_mass_b = 10.811
    molar_mass_o = 15.999
    molar_mass_alcali = massas[alcali]
    energy = energias[alcali]
    r_alcali = raios[alcali]

    b = x / (100 - x)
    c = densidade(x, alcali)
    d = 3 * b + 5
    e = c * 0.6022 * d / ((b * (2 * molar_mass_alcali + molar_mass_o)) + 2 * molar_mass_b + 3 * molar_mass_o)
    f = n4(x, alcali)
    g = 1 - f
    h = b * 2 / d
    i = g * 2 / d
    j = f * 2 / d
    k = (b + 3) / d
    l = ((4 / 3) * math.pi) * ((3 * i * 1.178**3) + (4 * j * 1.207**3)) / (3 * i + 4 * j)
    m = l * e * k
    n = (0.395 / (1 - 0.395)) * e * (4 / 3) * math.pi * i * (1.178**3) + (
        0.26 / (1 - 0.26)
    ) * e * (4 / 3) * math.pi * j * (1.207**3)
    o = (l * (3 / 4) / math.pi) ** (1 / 3)
    p = r_alcali - o
    q = (4 / 3) * math.pi * (p**3) * e * h
    r = q + n + m
    aa = 1 / e
    ab = h * energy + i * 655 + j * 3382
    ac = 2 * r * ab / aa
    ad = 0.27828 + 9.252e-5 * x
    ae = ac / (2 * (1 + ad))
    return {"H": h, "I": i, "J": j, "RUPF": r, "AB": ab, "E": ae}


def tg_model_mmc(x_percent, alcali, n_samples=10000, seed=1234):
    colunas = calcular_colunas(x_percent, alcali)
    g_bo3, g_bo4, t0 = 655, 3382, 540
    sigma_gbo3, sigma_gbo4 = 50, 121
    sigma_energy_dict = {"Na": 60, "Li": 129, "K": 190}
    energy_dict = {"Na": 962, "Li": 1372, "K": 493}

    seed_offset = {"Li": 11, "Na": 23, "K": 37}[alcali]
    rng = np.random.default_rng(seed + seed_offset + int(round(x_percent * 100)))
    energy_mod_samples = rng.normal(energy_dict[alcali], sigma_energy_dict[alcali], n_samples)
    g_bo3_samples = rng.normal(g_bo3, sigma_gbo3, n_samples)
    g_bo4_samples = rng.normal(g_bo4, sigma_gbo4, n_samples)

    i = colunas["I"]
    h = colunas["H"]
    j = colunas["J"]
    delta_m_samples = np.full(n_samples, h - 0.47)
    gi_xi_samples = h * energy_mod_samples + i * g_bo3_samples + j * g_bo4_samples
    tg_samples = (23 / 11) * (g_bo4_samples / 12 - (gi_xi_samples - g_bo3_samples / 3) * delta_m_samples) * (
        t0 / g_bo3_samples
    )
    return np.mean(tg_samples), np.std(tg_samples)


def generate_panel(alcali, csv_path, output_path, color):
    df = pd.read_csv(csv_path)
    x_vals = np.linspace(df["x"].min(), df["x"].max(), 30)
    tg_vals = []
    tg_errs = []
    for x in x_vals:
        tg_mean, tg_std = tg_model_mmc(x, alcali)
        tg_vals.append(tg_mean)
        tg_errs.append(tg_std)

    tg_vals = np.array(tg_vals)
    tg_errs = np.array(tg_errs)

    fig, ax = plt.subplots(figsize=(4.25, 4.25))
    ax.plot(x_vals, tg_vals, color=color, label=r"$\overline{T_g}$", linewidth=1.8)
    ax.fill_between(x_vals, tg_vals - tg_errs, tg_vals + tg_errs, alpha=0.25, color=color, label=r"$\sigma$")
    ax.scatter(df["x"], df["Tg"], color=color, edgecolor="k", linewidth=0.5, s=52, label="Experimental data")
    ax.set_title(f"x${alcali}_2$O.(100-x)$B_2O_3$", fontsize=14)
    ax.set_xlabel("x [mol%]", fontsize=13)
    ax.set_ylabel("$T_g$ [K]", fontsize=13)
    ax.tick_params(axis="both", labelsize=11)
    ax.legend(fontsize=10)
    fig.tight_layout()
    fig.savefig(output_path, dpi=600, bbox_inches="tight")
    plt.close(fig)


def generate_combined_figure(specs, output_path):
    fig, axs = plt.subplots(2, 2, figsize=(10.0, 10.0))
    panel_labels = {"K": "(a)", "Li": "(b)", "Na": "(c)"}

    for ax, (alcali, csv_path, _, color) in zip([axs[0, 0], axs[0, 1], axs[1, 0]], specs):
        df = pd.read_csv(csv_path)
        x_vals = np.linspace(df["x"].min(), df["x"].max(), 30)
        tg_vals = []
        tg_errs = []
        for x in x_vals:
            tg_mean, tg_std = tg_model_mmc(x, alcali)
            tg_vals.append(tg_mean)
            tg_errs.append(tg_std)

        tg_vals = np.array(tg_vals)
        tg_errs = np.array(tg_errs)

        line = ax.plot(x_vals, tg_vals, color=color, label=r"$\overline{T_g}$", linewidth=1.9)[0]
        band = ax.fill_between(
            x_vals,
            tg_vals - tg_errs,
            tg_vals + tg_errs,
            alpha=0.25,
            color=color,
            label=r"$\sigma$",
        )
        scatter = ax.scatter(
            df["x"],
            df["Tg"],
            color=color,
            edgecolor="k",
            linewidth=0.5,
            s=46,
            label="Experimental data",
        )

        ax.set_title(f"{panel_labels[alcali]} x${alcali}_2$O.(100-x)$B_2O_3$", fontsize=14)
        ax.set_xlabel("x [mol%]", fontsize=13)
        ax.set_ylabel("$T_g$ [K]", fontsize=13)
        ax.tick_params(axis="both", labelsize=11)

        ax.legend(
            [line, band, scatter],
            [r"$\overline{T_g}$", r"$\sigma$", "Experimental data"],
            loc="best",
            fontsize=10,
            frameon=False,
            handlelength=2.0,
        )

    axs[1, 1].axis("off")

    fig.tight_layout()
    fig.savefig(output_path, dpi=600, bbox_inches="tight")
    plt.close(fig)


def main():
    root = Path(__file__).resolve().parents[1]
    data_dir = root / "data"
    output_dir = root / "outputs"
    output_dir.mkdir(exist_ok=True)
    specs = [
        ("K", data_dir / "k.csv", output_dir / "mmc_k_en.pdf", "darkgreen"),
        ("Li", data_dir / "li.csv", output_dir / "mmc_li_en.pdf", "crimson"),
        ("Na", data_dir / "na.csv", output_dir / "mmc_na_en.pdf", "dodgerblue"),
    ]
    for alcali, csv_path, output_path, color in specs:
        generate_panel(alcali, csv_path, output_path, color)
        print(f"Saved {output_path}")
    generate_combined_figure(specs, output_dir / "mmc_combined_en.pdf")
    print(f"Saved {output_dir / 'mmc_combined_en.pdf'}")


if __name__ == "__main__":
    main()
