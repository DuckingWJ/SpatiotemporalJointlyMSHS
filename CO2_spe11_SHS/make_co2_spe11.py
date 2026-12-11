"""生成无噪声的二氧化碳垂直单程透过光谱，保存为 MATLAB 可读的 spe11。"""
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.io import savemat
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 修改这里的参数即可，不需要命令行选项
SIGMA1, SIGMA2 = 6313.0, 6378.0       # 波数范围，单位为每厘米
N_BINS, FINE_STEP = 640, 0.001        # 输出谱元数、细网格波数间隔
CO2_PPM, PHOTONS_PER_BIN = 420.0, 1e4 # 浓度、连续谱每谱元的模拟光子数
WING = 25.0                         # 谱线两侧的线翼截断范围
HEIGHT_EDGES_KM = np.array([         # 二十层大气的位势高度边界，单位为千米
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 14, 17, 20, 26, 32, 39, 43, 47, 50
], dtype=float)
OUTPUT = Path(__file__).resolve().parent
CACHE = OUTPUT / "hitran_cache"      # 首次下载谱线，以后复用缓存
NA, GRAVITY, MOLAR_MASS = 6.02214076e23, 9.80665, 0.0289644


def standard_atmosphere(height_m):
    """由位势高度计算标准大气温度和压力，分别以开尔文、帕为单位。"""
    z = np.asarray(height_m, dtype=float)
    if np.any((z < 0) | (z > 51000)):
        raise ValueError("高度必须在零至五十一千米之间")
    bounds = [0, 11000, 20000, 32000, 47000, 51000]
    lapse = [-0.0065, 0.0, 0.001, 0.0028, 0.0]  # 各段温度梯度，单位为开尔文每米
    temperature, pressure = np.empty_like(z), np.empty_like(z)
    t0, p0 = 288.15, 101325.0
    c = GRAVITY * MOLAR_MASS / 8.31432
    for lower, upper, rate in zip(bounds[:-1], bounds[1:], lapse):
        selected = (z >= lower) & (z <= upper)
        dz = z[selected] - lower
        temperature[selected] = t0 + rate * dz
        if rate == 0:
            pressure[selected] = p0 * np.exp(-c * dz / t0)
            p0 *= np.exp(-c * (upper - lower) / t0)
        else:
            pressure[selected] = p0 * (temperature[selected] / t0) ** (-c / rate)
            p0 *= ((t0 + rate * (upper - lower)) / t0) ** (-c / rate)
        t0 += rate * (upper - lower)
    return temperature, pressure


def main():
    try:
        import hapi
    except ImportError as exc:
        raise SystemExit("请先安装依赖：python -m pip install -r requirements.txt") from exc
    if not hasattr(hapi, "absorptionCoefficient_Voigt"):
        raise SystemExit("请安装 hitran-api，而不是同名的 hapi 软件包")

    # 使用二氧化碳的四种主要同位素，线强中已经包含天然丰度
    CACHE.mkdir(exist_ok=True)
    hapi.db_begin(str(CACHE))
    table = f"CO2_{SIGMA1-WING:g}_{SIGMA2+WING:g}_iso1234"
    if table not in hapi.tableList():
        hapi.VARIABLES["GLOBAL_HOST"] = "https://hitran.org"
        try:
            hapi.fetch_by_ids(table, [7, 8, 9, 10], SIGMA1 - WING, SIGMA2 + WING)
        except Exception as exc:
            raise RuntimeError("谱线下载失败，请检查网络和 HITRAN 服务的访问权限") from exc

    # 各层柱浓度由上下边界压差计算，避免厚层中点密度近似带来的误差
    height_edges = HEIGHT_EDGES_KM * 1000
    height_mid = (height_edges[:-1] + height_edges[1:]) / 2
    temperatures, pressures = standard_atmosphere(height_mid)
    _, p_edges = standard_atmosphere(height_edges)
    x_co2 = CO2_PPM * 1e-6
    columns = (p_edges[:-1] - p_edges[1:]) * NA / (GRAVITY * MOLAR_MASS) * 1e-4 * x_co2
    sigma_hr = np.linspace(SIGMA1, SIGMA2, round((SIGMA2-SIGMA1)/FINE_STEP) + 1)
    tau = np.zeros_like(sigma_hr)
    for j, (t, p, column) in enumerate(zip(temperatures, pressures, columns), 1):
        print(f"正在计算第 {j}/{len(columns)} 层：温度 {t:.2f} 开尔文，压力 {p/100:.2f} 百帕", flush=True)
        _, cross_section = hapi.absorptionCoefficient_Voigt(
            Components=[(2, i) for i in (1, 2, 3, 4)], SourceTables=table,
            Environment={"T": float(t), "p": float(p / 101325)},
            WavenumberGrid=sigma_hr, WavenumberWing=WING, WavenumberWingHW=0,
            IntensityThreshold=0, HITRAN_units=True,
            Diluent={"air": 1-x_co2, "self": x_co2})
        tau += cross_section * column  # 截面单位为平方厘米每分子，浓度只乘一次
    transmittance_hr = np.exp(-tau)

    # 先计算细网格透过率，再在每个输出谱元内取平均；这里不叠加任何噪声
    sigma_edges = np.linspace(SIGMA1, SIGMA2, N_BINS + 1)
    sigma = (sigma_edges[:-1] + sigma_edges[1:]) / 2
    bin_width = (SIGMA2 - SIGMA1) / N_BINS
    integral = cumulative_trapezoid(transmittance_hr, sigma_hr, initial=0)
    transmittance = np.diff(np.interp(sigma_edges, sigma_hr, integral)) / bin_width
    spe11 = PHOTONS_PER_BIN * transmittance
    profile = {"height_edges_km": HEIGHT_EDGES_KM, "height_mid_km": height_mid / 1000,
               "temperature_K": temperatures, "pressure_Pa": pressures,
               "co2_column_molecule_cm2": columns}
    savemat(OUTPUT / "spe11.mat", {
        "spe11": spe11[:, None], "sigma": sigma[:, None],
        "transmittance": transmittance[:, None], "sigma_edges": sigma_edges[:, None],
        "sigma_hr": sigma_hr[:, None], "transmittance_hr": transmittance_hr[:, None],
        "optical_depth_hr": tau[:, None], "sigma1": SIGMA1, "sigma2": SIGMA2,
        "bin_width": bin_width, "photons_per_bin": PHOTONS_PER_BIN, "profile": profile,
    }, do_compression=True)
    np.savetxt(OUTPUT / "spe11.csv", np.column_stack([sigma, transmittance, spe11]),
               delimiter=",", header="波数,透过率,模拟光子数", comments="", encoding="utf-8")

    # 模拟光子数只用于调节仿真强度，不代表经过定标的绝对辐亮度
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    fig, ax = plt.subplots(figsize=(10, 3.5), constrained_layout=True)
    ax.plot(sigma, spe11, linewidth=0.9)
    ax.set(xlabel="波数（每厘米）", ylabel="每谱元模拟光子数", title="无噪声二氧化碳垂直单程透过光谱")
    ax.grid(alpha=0.2)
    fig.savefig(OUTPUT / "co2_spe11.png", dpi=170)
    plt.close(fig)
    print(f"已保存 {N_BINS}×1 的无噪声光谱：{OUTPUT / 'spe11.mat'}")


if __name__ == "__main__":
    main()
