#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
浮阀塔（精馏段）课程设计计算与负荷性能图生成器
依据《化工原理》下册 P135–P155、例 3.1 口径，仅使用 Python 标准库。

用法：
    python design_calc.py --config example-41.json --out-dir out

输出：
    result.json          全部中间量、校核与五线系数
    result.md            公式结果汇总表（供整理进报告）
    load_performance.svg 五线负荷性能图（浏览器可直接打开）

注意：图 3.17 的 C20、图 3.23 的 Af/AT 与 Wd/D、图 3.26 的 CF 必须由使用者查图后填入
config；脚本不会自动“猜图值”。所有输入长度单位 m，流量 m³/s（Vh/Lh 由脚本换算为 m³/h）。
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from typing import Dict, List, Tuple

G = 9.81

DEFAULT_CONFIG = {
    "d0": 0.039,           # F1 型重阀阀孔直径, m
    "g": 9.81,
    "E": 1.0,              # 平直堰液流收缩系数
    "epsilon0": 0.5,       # 充气系数（水溶液）
    "phi": 0.5,            # 液泛校正系数（例3.1口径）
    "K": 1.0,              # 物性系数（表3.3，正常体系）
    "F0_leak": 5.0,        # 漏液控制 F0（例3.1取5）
    "theta_min": 5.0,      # 液相负荷上限按 θ=5 s
    "t": 0.075,            # 同一排孔心距, m
    "tprime": 0.080,       # 排间距, m
    "standard_D_mm": [600, 700, 800, 1000, 1200, 1400, 1600, 1800, 2000, 2200],
    "opening_range_pct": [10.0, 14.0],
    "dp_range_Pa": [265.0, 530.0],
}

REQUIRED = ["Vs", "Ls", "rhoL", "rhoV", "sigma_mN_m", "HT", "hL_design",
            "u_ratio", "lw_D", "F0_design", "Wc", "Ws", "C20", "CF"]


def num(x: float, nd: int = 4) -> str:
    """格式化数字，去掉多余的 0，保留有效感。"""
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "—"
    if abs(x) >= 1000:
        return f"{x:,.2f}"
    if abs(x) >= 10:
        return f"{x:.3f}".rstrip("0").rstrip(".")
    if abs(x) >= 1:
        return f"{x:.4f}".rstrip("0").rstrip(".")
    if x == 0:
        return "0"
    return f"{x:.{nd + 2}g}"


def area_bubbling(D: float, Wc: float, Wd: float, Ws: float) -> Tuple[float, float, float]:
    """式(3.17)：鼓泡区面积 Aa（arcsin 以角度计）。"""
    R = D / 2.0 - Wc
    x = D / 2.0 - (Wd + Ws)
    ratio = max(-1.0, min(1.0, x / R))
    angle_deg = math.degrees(math.asin(ratio))
    Aa = 2.0 * (x * math.sqrt(max(0.0, R * R - x * x)) + (math.pi / 180.0) * R * R * angle_deg)
    return Aa, R, x


def calc(cfg: Dict) -> Dict:
    c = dict(DEFAULT_CONFIG)
    c.update(cfg)
    missing = [k for k in REQUIRED if k not in c or c[k] is None]
    if missing:
        raise ValueError("缺少必填参数: " + ", ".join(missing))

    Vs = float(c["Vs"]); Ls = float(c["Ls"])
    rhoL = float(c["rhoL"]); rhoV = float(c["rhoV"])
    sigma_mN_m = float(c["sigma_mN_m"]); sigma = sigma_mN_m / 1000.0
    HT = float(c["HT"]); hL_design = float(c["hL_design"])
    u_ratio = float(c["u_ratio"]); lw_D = float(c["lw_D"])
    F0_design = float(c["F0_design"])
    d0 = float(c["d0"]); g = float(c["g"])
    epsilon0 = float(c["epsilon0"]); phi = float(c["phi"]); K = float(c["K"])
    Wc = float(c["Wc"]); Ws = float(c["Ws"])
    E = float(c["E"]); C20 = float(c["C20"]); CF = float(c["CF"])
    t = float(c["t"]); tprime = float(c["tprime"])
    F0_leak = float(c["F0_leak"]); theta_min = float(c["theta_min"])
    standard_mm = [float(v) for v in c["standard_D_mm"]]
    open_lo, open_hi = [float(v) for v in c["opening_range_pct"]]
    dp_lo, dp_hi = [float(v) for v in c["dp_range_Pa"]]

    # ---------- 1. 塔径 ----------
    Vh = Vs * 3600.0
    Lh = Ls * 3600.0
    FLV = (Lh / Vh) * math.sqrt(rhoL / rhoV)
    C = C20 * (sigma_mN_m / 20.0) ** 0.2
    umax = C * math.sqrt((rhoL - rhoV) / rhoV)
    u_design = u_ratio * umax
    D_calc = math.sqrt(4.0 * Vs / (math.pi * u_design))

    if "D" in c and c["D"] not in (None, ""):
        D = float(c["D"])
    else:
        candidates = [v / 1000.0 for v in standard_mm if v / 1000.0 >= D_calc - 1e-12]
        if not candidates:
            raise ValueError("标准塔径系列中没有不小于 D_calc 的塔径，请手动指定 D。")
        D = min(candidates)
    AT = math.pi * D * D / 4.0
    u_actual = Vs / AT
    u_ratio_actual = u_actual / umax
    D_is_standard = any(abs(D * 1000.0 - v) < 1e-6 for v in standard_mm)

    # ---------- 2. 溢流装置 ----------
    lw = lw_D * D
    how = 2.84e-3 * E * (Lh / lw) ** (2.0 / 3.0)
    hw_calc = hL_design - how
    if c.get("hw") not in (None, ""):
        hw = float(c["hw"])
    else:
        # 未指定时给出三位小数的初值，不自动替代用户确认
        hw = round(hw_calc, 3)
    if c.get("h0") not in (None, ""):
        h0 = float(c["h0"])
    else:
        h0 = round(hw - 0.006, 3)
    hL_actual = hw + how
    seal = hw - h0

    if "Af_AT" not in c or c["Af_AT"] in (None, ""):
        if abs(lw_D - 0.65) < 1e-9:
            Af_AT = 0.0745
        else:
            raise ValueError("请从图3.23查取并填入 Af_AT（lw/D=0.65 时可用 0.0745）。")
    else:
        Af_AT = float(c["Af_AT"])
    if "Wd_D" not in c or c["Wd_D"] in (None, ""):
        if abs(lw_D - 0.65) < 1e-9:
            Wd_D = 0.135
        else:
            raise ValueError("请从图3.23查取并填入 Wd_D（lw/D=0.65 时可用 0.135）。")
    else:
        Wd_D = float(c["Wd_D"])

    Af = Af_AT * AT
    Wd = Wd_D * D
    theta = Af * HT / Ls
    u0p = Ls / (lw * h0)
    hd = 0.153 * u0p ** 2  # 不设进口堰，式3.24

    # ---------- 3. 塔板布置、浮阀数与排列 ----------
    Aa, R, x = area_bubbling(D, Wc, Wd, Ws)
    u0_design = F0_design / math.sqrt(rhoV)
    N_calc = Vs / ((math.pi / 4.0) * d0 * d0 * u0_design)
    if c.get("N") not in (None, ""):
        N = int(c["N"])
        N_source = "用户指定"
    else:
        N = int(math.ceil(N_calc))
        N_source = "脚本默认向上取整（应与逐排布孔一致）"

    A0 = N * (math.pi / 4.0) * d0 * d0
    u0 = Vs / A0
    F0_actual = u0 * math.sqrt(rhoV)
    opening_pct = A0 / AT * 100.0
    tprime_est = Aa / (N * t)
    layout_area = N * t * tprime

    # ---------- 4. 流体力学 ----------
    uoc = (73.1 / rhoV) ** (1.0 / 1.825)
    if u0 < uoc:
        hc = 19.9 * (u0 ** 0.175) / rhoL
        hc_formula = "式(3.19a) 阀未全开: hc=19.9*u0^0.175/rhoL"
    else:
        hc = 5.34 * rhoV * u0 * u0 / (2.0 * rhoL * g)
        hc_formula = "式(3.19b) 阀全开: hc=5.34*rhoV*u0^2/(2*rhoL*g)"
    hl = epsilon0 * hL_actual
    h_sigma_est = 2.0 * sigma / (0.006 * rhoL * g)  # 仅作量级参考，按 P145 忽略
    hp = hc + hl
    dp = hp * rhoL * g
    Hd = hp + hL_actual + hd
    phi_limit = phi * (HT + hw)

    ZL = D - 2.0 * Wd
    Ab = AT - 2.0 * Af
    sqrt_rho = math.sqrt(rhoV / (rhoL - rhoV))
    Fp1 = (Vs * sqrt_rho + 1.36 * Ls * ZL) / (K * CF * Ab) * 100.0
    Fp2 = Vs * sqrt_rho / (0.78 * K * CF * AT) * 100.0

    if "max_fogging_pct" in c and c["max_fogging_pct"] not in (None, ""):
        max_fogging = float(c["max_fogging_pct"])
    else:
        max_fogging = 70.0 if D < 0.9 else 80.0

    # ---------- 5. 负荷性能图 ----------
    # ① 雾沫夹带线 Vs = fog_A - fog_B * Ls
    fog_A = 0.8 * K * CF * Ab / sqrt_rho
    fog_B = 1.36 * ZL / sqrt_rho

    # ② 液泛线 a*Vs^2 = b - d*Ls^(2/3) - c_coef*Ls^2
    a_flood = 5.34 * rhoV / (2.0 * rhoL * g * A0 * A0)
    k_how = 2.84e-3 * E * (3600.0 / lw) ** (2.0 / 3.0)
    b_flood = phi * (HT + hw) - (1.0 + epsilon0) * hw
    d_flood = (1.0 + epsilon0) * k_how
    c_flood = 0.153 / (lw * h0) ** 2
    if a_flood <= 0 or b_flood <= 0:
        raise ValueError("液泛线系数异常：b<=0 或 a<=0，请检查 φ、HT、hw。")
    flood_B = b_flood / a_flood
    flood_D = d_flood / a_flood
    flood_C = c_flood / a_flood

    def flood_vs(ls_val: float) -> float:
        val = flood_B - flood_D * (ls_val ** (2.0 / 3.0)) - flood_C * ls_val * ls_val
        return math.sqrt(val) if val >= 0 else float("nan")

    # ③ ④ ⑤
    Ls_max = Af * HT / theta_min
    Vs_min = A0 * F0_leak / math.sqrt(rhoV)
    Ls_min = (0.006 / (2.84e-3 * E)) ** 1.5 * lw / 3600.0

    # 操作线 Ls = k_op * Vs
    k_op = Ls / Vs
    # 与雾沫夹带线交点
    Vs_limit_fog = fog_A / (1.0 + fog_B * k_op)

    # 与液泛线交点： (1 + C*k^2) Vs^2 + D*k^(2/3) Vs^(2/3) - B = 0
    def flood_eq(vs_val: float) -> float:
        return (1.0 + flood_C * k_op * k_op) * vs_val * vs_val + flood_D * (k_op ** (2.0 / 3.0)) * (vs_val ** (2.0 / 3.0)) - flood_B

    lo_b, hi_b = 0.0, max(1.0, math.sqrt(max(flood_B, 1e-9) / max(1e-12, 1.0 + flood_C * k_op * k_op)) * 2.0 + 1.0)
    for _ in range(200):
        mid = (lo_b + hi_b) / 2.0
        if flood_eq(mid) < 0:
            lo_b = mid
        else:
            hi_b = mid
    Vs_limit_flood = (lo_b + hi_b) / 2.0

    Vs_limit_lsmax = Ls_max / k_op
    upper_candidates = [
        ("雾沫夹带线", Vs_limit_fog),
        ("液泛线", Vs_limit_flood),
        ("液相负荷上限线", Vs_limit_lsmax),
    ]
    upper_name, Vs_max = min(upper_candidates, key=lambda z: z[1])
    lower_candidates = [
        ("漏液线", Vs_min),
        ("液相负荷下限线", Ls_min / k_op),
    ]
    lower_name, Vs_min_eff = max(lower_candidates, key=lambda z: z[1])
    Ls_at_vsmax = k_op * Vs_max
    Ls_at_vsmin = k_op * Vs_min_eff
    elastic = Vs_max / Vs_min_eff if Vs_min_eff > 0 else float("nan")

    # 设计点所在位置是否在适宜区内
    fog_at_design = fog_A - fog_B * Ls
    flood_at_design = flood_vs(Ls)
    upper_at_design = min(fog_at_design, flood_at_design if not math.isnan(flood_at_design) else float("inf"))
    design_point_ok = (Ls_min < Ls < Ls_max) and (Vs_min < Vs < upper_at_design) and (Vs_min_eff <= Vs <= Vs_max)

    # 曲线点表（按教材风格取 Ls 点）
    point_ls = [Ls_min, Ls, Ls_max]
    for frac in (0.1, 0.3, 0.5, 0.7, 0.9):
        point_ls.append(Ls_min + frac * (Ls_max - Ls_min))
    points = []
    for ls_val in sorted(set(round(v, 7) for v in point_ls)):
        points.append({
            "Ls": ls_val,
            "Vs_fog": fog_A - fog_B * ls_val,
            "Vs_flood": flood_vs(ls_val),
        })

    # ---------- 6. 校核 ----------
    checks: List[Tuple[str, str, str]] = []

    def add(name: str, ok: bool, detail: str, warn: bool = False) -> None:
        checks.append((name, "合格" if ok else ("需说明" if warn else "不合格"), detail))

    add("标准塔径 D", D_is_standard, f"D={num(D)} m；D_calc={num(D_calc)} m；标准系列 {standard_mm}")
    add("实际空塔气速比 u/umax", 0.6 <= u_ratio_actual <= 0.8,
        f"u={num(u_actual)} m/s, umax={num(umax)} m/s, u/umax={num(u_ratio_actual)}"
        + ("" if 0.6 <= u_ratio_actual <= 0.8 else "（圆整跳档所致，需在报告中说明）"), warn=not (0.6 <= u_ratio_actual <= 0.8))
    add("堰长比 lw/D", 0.6 <= lw_D <= 0.8, f"lw={num(lw)} m, lw/D={num(lw_D)}")
    add("堰上液层高 how", 0.006 <= how <= 0.07, f"how={num(how)} m = {num(how*1000)} mm（要求≥6 mm，通常≤60~70 mm）")
    hw_ok = (0.03 <= hw <= 0.05) and (0.05 - how <= hw <= 0.1 - how + 1e-12)
    add("堰高 hw", hw_ok, f"hw={num(hw)} m = {num(hw*1000)} mm；式(3.9)区间 [{num(0.05-how)}, {num(0.1-how)}] m")
    add("降液管停留时间 θ", theta >= theta_min, f"θ={num(theta)} s（要求≥{num(theta_min)} s，教材≥3~5 s）")
    add("底隙流速 u0′", 0.07 <= u0p <= 0.25, f"u0′={num(u0p)} m/s（0.07~0.25 m/s）")
    h0_ok = h0 >= 0.025
    add("底隙高度 h0", h0_ok, f"h0={num(h0)} m = {num(h0*1000)} mm（≥25 mm；大塔约 40 mm，最大150 mm）")
    add("6 mm 液封 hw−h0", seal >= 0.006 - 1e-9, f"hw−h0={num(seal)} m = {num(seal*1000)} mm（要求≥6 mm）")
    add("浮阀数 N 与计算值", True,
        f"N={N}（{N_source}）；N_calc={num(N_calc, 3)}；A0={num(A0, 6)} m²", warn=True)
    add("开孔率 A0/AT", open_lo <= opening_pct <= open_hi,
        f"{num(opening_pct)}%（要求 {num(open_lo)}%~{num(open_hi)}%）")
    add("阀孔动能因子 F0", 9.0 <= F0_actual <= 12.0,
        f"设计 F0={num(F0_design)}；实际 F0={num(F0_actual)}（F1重阀 9~12）",
        warn=not (9.0 <= F0_actual <= 12.0))
    tprime_std = any(abs(tprime - v) < 1e-9 for v in (0.065, 0.080, 0.100))
    add("排间距 t′", tprime_std, f"t′={num(tprime*1000)} mm；估算 {num(tprime_est*1000)} mm；教材系列 65/80/100 mm",
        warn=not tprime_std)
    add("排列面积 N·t·t′ ≤ Aa", layout_area <= Aa + 1e-12,
        f"N·t·t′={num(layout_area)} m²，Aa={num(Aa)} m²，裕量 {num(Aa-layout_area)} m²")
    add("单板压降 Δp", dp_lo <= dp <= dp_hi,
        f"Δp={num(dp, 6)} Pa（推荐 {num(dp_lo)}~{num(dp_hi)} Pa；超限可微调 hL/hw 并重算）",
        warn=not (dp_lo <= dp <= dp_hi))
    add("液泛判据 Hd ≤ φ(HT+hw)", Hd <= phi_limit + 1e-12,
        f"Hd={num(Hd)} m，φ(HT+hw)={num(phi_limit)} m")
    add("泛点率 Fp1", Fp1 <= max_fogging + 1e-9, f"Fp1={num(Fp1, 4)}%（上限 {num(max_fogging)}%）")
    add("泛点率 Fp2", Fp2 <= max_fogging + 1e-9, f"Fp2={num(Fp2, 4)}%（上限 {num(max_fogging)}%）")
    add("操作点位于适宜区", design_point_ok,
        f"设计点 (Ls={num(Ls)}, Vs={num(Vs)})；上限 Vs,max={num(Vs_max)}，下限 Vs,min={num(Vs_min_eff)}；"
        f"Ls 范围 [{num(Ls_min)}, {num(Ls_max)}]")
    add("操作弹性", upper_name in ("雾沫夹带线", "液泛线") and Vs_min_eff > 0,
        f"Vs,max/Vs,min = {num(Vs_max)}/{num(Vs_min_eff)} = {num(elastic, 4)}；上限由{upper_name}控制，下限由{lower_name}控制",
        warn=True)

    result = {
        "inputs": {k: c.get(k) for k in ["Vs", "Ls", "rhoL", "rhoV", "sigma_mN_m", "d0", "HT", "hL_design",
                                          "u_ratio", "lw_D", "F0_design", "epsilon0", "phi", "K", "Wc", "Ws", "E",
                                          "C20", "CF", "N", "hw", "h0", "t", "tprime", "Af_AT", "Wd_D",
                                          "theta_min", "F0_leak", "max_fogging_pct"]},
        "geometry": {
            "Vh": Vh, "Lh": Lh, "FLV": FLV, "C": C, "umax": umax, "u_design": u_design,
            "D_calc": D_calc, "D": D, "AT": AT, "u_actual": u_actual, "u_ratio_actual": u_ratio_actual,
            "lw": lw, "how": how, "hL_actual": hL_actual, "hw_calc": hw_calc, "hw": hw,
            "Af": Af, "Wd": Wd, "theta": theta, "h0": h0, "u0p": u0p, "seal": seal,
            "R": R, "x": x, "Aa": Aa, "u0_design": u0_design, "N_calc": N_calc, "N": N,
            "A0": A0, "u0": u0, "F0_actual": F0_actual, "opening_pct": opening_pct,
            "tprime_est": tprime_est, "layout_area": layout_area,
        },
        "hydraulics": {
            "uoc": uoc, "hc": hc, "hc_formula": hc_formula, "hl": hl, "h_sigma_est": h_sigma_est,
            "hp": hp, "dp": dp, "hd": hd, "Hd": Hd, "phi_limit": phi_limit,
            "ZL": ZL, "Ab": Ab, "sqrt_rho": sqrt_rho, "Fp1": Fp1, "Fp2": Fp2,
            "max_fogging": max_fogging,
        },
        "load_diagram": {
            "fog_intercept": fog_A, "fog_slope": fog_B,
            "flood_a": a_flood, "flood_b": b_flood, "flood_d": d_flood, "flood_c": c_flood,
            "flood_B": flood_B, "flood_D": flood_D, "flood_C": flood_C,
            "Ls_max": Ls_max, "Vs_min": Vs_min, "Ls_min": Ls_min,
            "k_op": k_op,
            "Vs_limit_fog": Vs_limit_fog, "Vs_limit_flood": Vs_limit_flood, "Vs_limit_lsmax": Vs_limit_lsmax,
            "upper_control": upper_name, "lower_control": lower_name,
            "Vs_max": Vs_max, "Vs_min_eff": Vs_min_eff,
            "Ls_at_vsmax": Ls_at_vsmax, "Ls_at_vsmin": Ls_at_vsmin, "elastic": elastic,
            "design_point_ok": design_point_ok,
            "points": points,
        },
        "checks": [{"item": a, "status": b, "detail": d} for a, b, d in checks],
        "config_used": c,
    }
    return result


def fmt_eq_flood(r: Dict) -> Tuple[str, str]:
    ld = r["load_diagram"]
    norm = f"Vs² = {num(ld['flood_B'])} − {num(ld['flood_D'])}·Ls^(2/3) − {num(ld['flood_C'])}·Ls²"
    raw = (f"{num(ld['flood_a'], 6)}·Vs² = {num(ld['flood_b'], 6)} − "
           f"{num(ld['flood_d'], 6)}·Ls^(2/3) − {num(ld['flood_c'], 6)}·Ls²")
    return norm, raw


def write_markdown(r: Dict, path: str) -> None:
    g = r["geometry"]; h = r["hydraulics"]; ld = r["load_diagram"]
    norm_eq, raw_eq = fmt_eq_flood(r)
    lines: List[str] = []
    lines.append("# 浮阀塔（精馏段）设计计算结果（脚本复核稿）\n")
    lines.append("> 说明：本文件是数值复核与汇总，不是最终回答；正式输出仍应按教材例 3.1 逐项写出公式、代入、单位和过程。\n")

    lines.append("## 一、设计条件与自选参数\n")
    lines.append("| 项目 | 符号 | 数值 | 单位 |\n|---|---|---|---|")
    ins = r["inputs"]
    rows = [
        ("气相流量", "Vs", num(ins["Vs"]), "m³/s"),
        ("液相流量", "Ls", num(ins["Ls"]), "m³/s"),
        ("气相密度", "ρV", num(ins["rhoV"]), "kg/m³"),
        ("液相密度", "ρL", num(ins["rhoL"]), "kg/m³"),
        ("液相表面张力", "σ", num(ins["sigma_mN_m"]), "mN/m"),
        ("板间距", "HT", num(ins["HT"]), "m"),
        ("板上液层高度（名义）", "hL", num(ins["hL_design"]), "m"),
        ("空塔气速系数", "u/umax", num(ins["u_ratio"]), "—"),
        ("堰长比", "lw/D", num(ins["lw_D"]), "—"),
        ("阀孔动能因子（设计）", "F0", num(ins["F0_design"]), "—"),
        ("充气系数", "ε0", num(ins["epsilon0"]), "—"),
        ("液泛校正系数", "φ", num(ins["phi"]), "—"),
        ("物性系数", "K", num(ins["K"]), "—"),
        ("阀孔直径", "d0", num(ins["d0"]), "m"),
        ("堰高（最终）", "hw", num(ins["hw"] if ins.get("hw") not in (None, "") else g["hw"]), "m"),
        ("底隙高度（最终）", "h0", num(ins["h0"] if ins.get("h0") not in (None, "") else g["h0"]), "m"),
        ("孔心距 / 排距", "t / t′", f"{num(ins['t']*1000)} / {num(ins['tprime']*1000)}", "mm"),
    ]
    for a, b, c, d in rows:
        lines.append(f"| {a} | {b} | {c} | {d} |")

    lines.append("\n## 二、塔板工艺尺寸\n")
    lines.append("| 项目 | 符号 | 数值 | 单位 |\n|---|---|---|---|")
    rows2 = [
        ("气相体积流量", "Vh", num(g["Vh"]), "m³/h"),
        ("液相体积流量", "Lh", num(g["Lh"]), "m³/h"),
        ("液气动能因子", "FLV", num(g["FLV"]), "—"),
        ("负荷系数（查图3.17）", "C20", num(ins["C20"]), "m/s"),
        ("修正负荷系数", "C", num(g["C"]), "m/s"),
        ("泛点气速", "umax", num(g["umax"]), "m/s"),
        ("设计空塔气速", "u_design", num(g["u_design"]), "m/s"),
        ("计算塔径", "D_calc", num(g["D_calc"]), "m"),
        ("圆整塔径", "D", num(g["D"]), "m"),
        ("塔截面积", "AT", num(g["AT"], 6), "m²"),
        ("实际空塔气速", "u", num(g["u_actual"]), "m/s"),
        ("实际 u/umax", "u/umax", num(g["u_ratio_actual"]), "—"),
        ("堰长", "lw", num(g["lw"]), "m"),
        ("堰上液层高", "how", num(g["how"]), "m"),
        ("实际板上液层高", "hL_actual", num(g["hL_actual"]), "m"),
        ("堰高（初算）", "hw_calc", num(g["hw_calc"]), "m"),
        ("堰高（最终）", "hw", num(g["hw"]), "m"),
        ("降液管面积", "Af", num(g["Af"], 6), "m²"),
        ("降液管宽度", "Wd", num(g["Wd"]), "m"),
        ("停留时间", "θ", num(g["theta"]), "s"),
        ("底隙高度（最终）", "h0", num(g["h0"]), "m"),
        ("底隙流速", "u0′", num(g["u0p"]), "m/s"),
        ("液封高度", "hw−h0", num(g["seal"]), "m"),
        ("鼓泡区半径", "R", num(g["R"]), "m"),
        ("鼓泡区半宽", "x", num(g["x"]), "m"),
        ("鼓泡区面积", "Aa", num(g["Aa"], 6), "m²"),
        ("设计阀孔气速", "u0_design", num(g["u0_design"]), "m/s"),
        ("计算浮阀数", "N_calc", num(g["N_calc"], 3), "个"),
        ("取用浮阀数", "N", str(g["N"]), "个"),
        ("阀孔总面积", "A0", num(g["A0"], 6), "m²"),
        ("实际阀孔气速", "u0", num(g["u0"]), "m/s"),
        ("实际阀孔动能因子", "F0", num(g["F0_actual"]), "—"),
        ("开孔率", "A0/AT", num(g["opening_pct"], 4), "%"),
        ("排间距估算", "t′_est", num(g["tprime_est"]), "m"),
    ]
    for a, b, c, d in rows2:
        lines.append(f"| {a} | {b} | {c} | {d} |")

    lines.append("\n## 三、塔板流体力学验算\n")
    lines.append("| 项目 | 符号 | 数值 | 单位/说明 |\n|---|---|---|---|")
    rows3 = [
        ("临界阀孔气速", "uoc", num(h["uoc"]), "m/s"),
        ("干板阻力", "hc", num(h["hc"]), "m 液柱；" + h["hc_formula"]),
        ("液层阻力", "hl", num(h["hl"]), "m 液柱"),
        ("总压降（液柱）", "hp", num(h["hp"]), "m 液柱"),
        ("单板压降", "Δp", num(h["dp"], 6), "Pa"),
        ("降液管压头损失", "hd", num(h["hd"]), "m 液柱"),
        ("降液管清液层高", "Hd", num(h["Hd"]), "m 液柱"),
        ("允许值", "φ(HT+hw)", num(h["phi_limit"]), "m 液柱"),
        ("液流长度", "ZL", num(h["ZL"]), "m"),
        ("液流面积", "Ab", num(h["Ab"], 6), "m²"),
        ("泛点率（式3.27）", "Fp1", num(h["Fp1"], 4), "%"),
        ("泛点率（式3.28）", "Fp2", num(h["Fp2"], 4), "%"),
        ("表面张力阻力（参考，按教材忽略）", "hσ", num(h["h_sigma_est"]), "m 液柱"),
    ]
    for a, b, c, d in rows3:
        lines.append(f"| {a} | {b} | {c} | {d} |")

    lines.append("\n## 四、负荷性能图\n")
    lines.append("1. **雾沫夹带线**：")
    lines.append(f"   `Vs = {num(ld['fog_intercept'])} − {num(ld['fog_slope'])}·Ls`")
    lines.append("\n2. **液泛线**：")
    lines.append(f"   - 未归一化：`{raw_eq}`")
    lines.append(f"   - 归一化：`{norm_eq}`")
    lines.append(f"\n3. **液相负荷上限线**：`Ls,max = {num(ld['Ls_max'])} m³/s`")
    lines.append(f"\n4. **漏液线**：`Vs,min = {num(ld['Vs_min'])} m³/s`")
    lines.append(f"\n5. **液相负荷下限线**：`Ls,min = {num(ld['Ls_min'])} m³/s`")
    lines.append(f"\n操作线：过原点，`Ls/Vs = {num(ld['k_op'])}`（斜率 `Vs/Ls = {num(1/ld['k_op'])}`）。")
    lines.append(f"\n- 雾沫夹带线交点：`Vs = {num(ld['Vs_limit_fog'])} m³/s`")
    lines.append(f"- 液泛线交点：`Vs = {num(ld['Vs_limit_flood'])} m³/s`")
    lines.append(f"- 液相上限约束：`Vs = {num(ld['Vs_limit_lsmax'])} m³/s`")
    lines.append(f"- **气相上限** `Vs,max = {num(ld['Vs_max'])} m³/s`（由{ld['upper_control']}控制），对应 `Ls = {num(ld['Ls_at_vsmax'])} m³/s`")
    lines.append(f"- **气相下限** `Vs,min = {num(ld['Vs_min_eff'])} m³/s`（由{ld['lower_control']}控制），对应 `Ls = {num(ld['Ls_at_vsmin'])} m³/s`")
    lines.append(f"- **操作弹性** `= {num(ld['Vs_max'])}/{num(ld['Vs_min_eff'])} = {num(ld['elastic'], 4)}`")
    lines.append(f"- 设计点 `({num(r['inputs']['Ls'])}, {num(r['inputs']['Vs'])})` 是否在适宜区：{'是' if ld['design_point_ok'] else '否'}")

    lines.append("\n### 曲线取点\n")
    lines.append("| Ls / (m³/s) | Vs（雾沫夹带线） / (m³/s) | Vs（液泛线） / (m³/s) |\n|---:|---:|---:|")
    for p in ld["points"]:
        lines.append(f"| {num(p['Ls'], 6)} | {num(p['Vs_fog'])} | {num(p['Vs_flood'])} |")

    lines.append("\n## 五、逐项校核\n")
    lines.append("| 项目 | 判定 | 说明 |\n|---|---|---|")
    for ch in r["checks"]:
        lines.append(f"| {ch['item']} | {ch['status']} | {ch['detail']} |")

    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def write_svg(r: Dict, path: str) -> None:
    g = r["geometry"]; ld = r["load_diagram"]
    ins = r["inputs"]
    W, H = 1240, 720
    left, right, top, bottom = 90, 350, 70, 80
    pw, ph = W - left - right, H - top - bottom

    x_min = 0.0
    x_max = max(ld["Ls_max"] * 1.18, ins["Ls"] * 1.4, 1e-4)
    y_top_candidates = [ld["fog_intercept"], ld["flood_B"] ** 0.5, ins["Vs"] * 2.4, ld["Vs_max"] * 1.3]
    y_max = max(v for v in y_top_candidates if not math.isnan(v)) * 1.08
    if y_max <= 0:
        y_max = 1.0

    def sx(xv: float) -> float:
        return left + (xv - x_min) / (x_max - x_min) * pw

    def sy(yv: float) -> float:
        return top + ph - (yv - 0.0) / (y_max - 0.0) * ph

    def path_from_points(points: List[Tuple[float, float]]) -> str:
        return " ".join(f"{'M' if i == 0 else 'L'} {sx(x):.2f} {sy(y):.2f}" for i, (x, y) in enumerate(points))

    def clip_line(func, n: int = 240) -> List[Tuple[float, float]]:
        pts: List[Tuple[float, float]] = []
        for i in range(n + 1):
            xv = ld["Ls_min"] + (ld["Ls_max"] - ld["Ls_min"]) * i / n
            yv = func(xv)
            if yv is None or math.isnan(yv):
                continue
            if -0.02 * y_max <= yv <= y_max * 1.02:
                pts.append((xv, max(0.0, yv)))
        return pts

    fog = lambda xv: ld["fog_intercept"] - ld["fog_slope"] * xv
    flood = lambda xv: (math.sqrt(ld["flood_B"] - ld["flood_D"] * (xv ** (2.0 / 3.0)) - ld["flood_C"] * xv * xv)
                        if (ld["flood_B"] - ld["flood_D"] * (xv ** (2.0 / 3.0)) - ld["flood_C"] * xv * xv) >= 0 else float("nan"))

    svg: List[str] = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
    svg.append('<rect width="100%" height="100%" fill="#ffffff"/>')
    svg.append('<style>text{font-family:"Microsoft YaHei","SimHei","PingFang SC",Arial,sans-serif;fill:#1f2937;}'
               '.grid{stroke:#e5e7eb;stroke-width:1}.axis{stroke:#111827;stroke-width:1.6}'
               '.tick{font-size:13px}.label{font-size:15px}.title{font-size:22px;font-weight:700}'
               '.legend{font-size:13px}.small{font-size:12px;fill:#4b5563}</style>')

    # 网格与刻度
    nx = 8
    for i in range(nx + 1):
        xv = x_min + (x_max - x_min) * i / nx
        px = sx(xv)
        svg.append(f'<line class="grid" x1="{px:.1f}" y1="{top}" x2="{px:.1f}" y2="{top+ph}"/>')
        svg.append(f'<text class="tick" x="{px:.1f}" y="{top+ph+24}" text-anchor="middle">{xv:.5f}</text>')
    ny = 7
    for i in range(ny + 1):
        yv = y_max * i / ny
        py = sy(yv)
        svg.append(f'<line class="grid" x1="{left}" y1="{py:.1f}" x2="{left+pw}" y2="{py:.1f}"/>')
        svg.append(f'<text class="tick" x="{left-10}" y="{py+4:.1f}" text-anchor="end">{yv:.2f}</text>')

    # 坐标轴
    svg.append(f'<line class="axis" x1="{left}" y1="{top}" x2="{left}" y2="{top+ph}"/>')
    svg.append(f'<line class="axis" x1="{left}" y1="{top+ph}" x2="{left+pw}" y2="{top+ph}"/>')
    svg.append(f'<text class="title" x="{left}" y="42">浮阀塔负荷性能图（Vs–Ls）</text>')
    svg.append(f'<text class="label" x="{left+pw/2:.1f}" y="{H-28}" text-anchor="middle">液相体积流量 Ls / (m³/s)</text>')
    svg.append(f'<text class="label" transform="translate(24,{top+ph/2:.1f}) rotate(-90)" text-anchor="middle">气相体积流量 Vs / (m³/s)</text>')

    # 适宜区填充
    upper_pts: List[Tuple[float, float]] = []
    lower_pts: List[Tuple[float, float]] = []
    n = 180
    for i in range(n + 1):
        xv = ld["Ls_min"] + (ld["Ls_max"] - ld["Ls_min"]) * i / n
        yf = fog(xv)
        yfl = flood(xv)
        if math.isnan(yfl):
            yfl = float("inf")
        yup = min(yf, yfl)
        if yup > ld["Vs_min"]:
            upper_pts.append((xv, min(yup, y_max)))
            lower_pts.append((xv, max(ld["Vs_min"], 0.0)))
    if upper_pts:
        polygon = upper_pts + list(reversed(lower_pts))
        d = path_from_points(polygon) + " Z"
        svg.append(f'<path d="{d}" fill="#bbf7d0" fill-opacity="0.55" stroke="none"/>')

    # 五条线
    fog_pts = clip_line(fog)
    flood_pts = clip_line(flood)
    if fog_pts:
        svg.append(f'<path d="{path_from_points(fog_pts)}" fill="none" stroke="#2563eb" stroke-width="2.4"/>')
    if flood_pts:
        svg.append(f'<path d="{path_from_points(flood_pts)}" fill="none" stroke="#d97706" stroke-width="2.4"/>')
    # ③ Ls max, ⑤ Ls min
    svg.append(f'<line x1="{sx(ld["Ls_max"]):.2f}" y1="{top}" x2="{sx(ld["Ls_max"]):.2f}" y2="{top+ph}" stroke="#dc2626" stroke-width="2" stroke-dasharray="7 5"/>')
    svg.append(f'<line x1="{sx(ld["Ls_min"]):.2f}" y1="{top}" x2="{sx(ld["Ls_min"]):.2f}" y2="{top+ph}" stroke="#dc2626" stroke-width="2" stroke-dasharray="7 5"/>')
    # ④ Vs min
    svg.append(f'<line x1="{left}" y1="{sy(ld["Vs_min"]):.2f}" x2="{left+pw}" y2="{sy(ld["Vs_min"]):.2f}" stroke="#dc2626" stroke-width="2" stroke-dasharray="7 5"/>')

    # 操作线
    op_end_x = min(x_max, ld["Ls_max"] * 1.05)
    op_end_y = (op_end_x / ld["k_op"])
    if op_end_y > y_max:
        op_end_y = y_max
        op_end_x = op_end_y * ld["k_op"]
    svg.append(f'<line x1="{sx(0):.2f}" y1="{sy(0):.2f}" x2="{sx(op_end_x):.2f}" y2="{sy(op_end_y):.2f}" stroke="#374151" stroke-width="1.8"/>')

    # 设计点与上下限点
    dx, dy = ins["Ls"], ins["Vs"]
    svg.append(f'<circle cx="{sx(dx):.2f}" cy="{sy(dy):.2f}" r="6" fill="#111827"/>')
    svg.append(f'<text class="small" x="{sx(dx)+10:.2f}" y="{sy(dy)-8:.2f}">设计点 ({dx:.3g}, {dy:.3g})</text>')
    ux, uy = ld["Ls_at_vsmax"], ld["Vs_max"]
    if ux <= x_max and uy <= y_max:
        svg.append(f'<circle cx="{sx(ux):.2f}" cy="{sy(uy):.2f}" r="5.5" fill="#2563eb"/>')
        svg.append(f'<text class="small" x="{sx(ux)+8:.2f}" y="{sy(uy)+4:.2f}">上限 ({ux:.4g}, {uy:.4g})</text>')
    lx, ly = ld["Ls_at_vsmin"], ld["Vs_min_eff"]
    if lx <= x_max and ly <= y_max:
        svg.append(f'<circle cx="{sx(lx):.2f}" cy="{sy(ly):.2f}" r="5.5" fill="#16a34a"/>')
        svg.append(f'<text class="small" x="{sx(lx)+8:.2f}" y="{sy(ly)+4:.2f}">下限 ({lx:.4g}, {ly:.4g})</text>')

    # 图例（放在右侧独立区域，避免压住曲线）
    lx0, ly0 = left + pw + 16, top + 8
    box_w, box_h = 320, 205
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="{box_w}" height="{box_h}" rx="6" fill="#ffffff" stroke="#d1d5db"/>')
    norm_eq, _ = fmt_eq_flood(r)
    legend_lines = [
        ("#2563eb", "实线", "① 雾沫夹带线"),
        ("#d97706", "实线", "② 液泛线"),
        ("#dc2626", "虚线", "③ Ls,max 垂线  ④ 漏液线"),
        ("#dc2626", "虚线", "⑤ Ls,min 垂线"),
        ("#374151", "实线", "操作线"),
    ]
    yy = ly0 + 22
    for color, dash, text in legend_lines:
        if dash == "实线":
            svg.append(f'<line x1="{lx0+12}" y1="{yy-4}" x2="{lx0+42}" y2="{yy-4}" stroke="{color}" stroke-width="2.2"/>')
        else:
            svg.append(f'<line x1="{lx0+12}" y1="{yy-4}" x2="{lx0+42}" y2="{yy-4}" stroke="{color}" stroke-width="2" stroke-dasharray="6 4"/>')
        svg.append(f'<text class="legend" x="{lx0+50}" y="{yy}">{text}</text>')
        yy += 22
    svg.append(f'<text class="small" style="font-size:11.5px" x="{lx0+12}" y="{yy+8}">① Vs = {ld["fog_intercept"]:.4f} − {ld["fog_slope"]:.4f}·Ls</text>')
    svg.append(f'<text class="small" style="font-size:11.5px" x="{lx0+12}" y="{yy+25}">② {norm_eq}</text>')
    svg.append(f'<text class="small" style="font-size:11.5px" x="{lx0+12}" y="{yy+42}">③ {ld["Ls_max"]:.5f}  ④ {ld["Vs_min"]:.4f}  ⑤ {ld["Ls_min"]:.6f}</text>')
    svg.append(f'<text class="small" style="font-size:11.5px" x="{lx0+12}" y="{yy+60}">操作弹性 = {ld["elastic"]:.3f}（上限：{ld["upper_control"]}）</text>')
    svg.append('</svg>')

    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(svg))


def main() -> int:
    ap = argparse.ArgumentParser(description="浮阀塔精馏段课程设计计算与负荷性能图生成器")
    ap.add_argument("--config", required=True, help="JSON 参数文件路径")
    ap.add_argument("--out-dir", default="course-design-output", help="输出目录")
    args = ap.parse_args()

    with open(args.config, "r", encoding="utf-8") as f:
        cfg = json.load(f)
    r = calc(cfg)
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "result.json"), "w", encoding="utf-8") as f:
        json.dump(r, f, ensure_ascii=False, indent=2)
    write_markdown(r, os.path.join(args.out_dir, "result.md"))
    write_svg(r, os.path.join(args.out_dir, "load_performance.svg"))

    g = r["geometry"]; ld = r["load_diagram"]; h = r["hydraulics"]
    print("计算完成：")
    print(f"  D = {g['D']:.3g} m, AT = {g['AT']:.5f} m2, N = {g['N']}, 开孔率 = {g['opening_pct']:.2f}%")
    print(f"  hw = {g['hw']*1000:.1f} mm, how = {g['how']*1000:.2f} mm, h0 = {g['h0']*1000:.1f} mm, 液封 = {g['seal']*1000:.1f} mm")
    print(f"  dP = {h['dp']:.2f} Pa, Hd = {h['Hd']:.4f} m, phi(HT+hw) = {h['phi_limit']:.4f} m, Fp1 = {h['Fp1']:.2f}%")
    print(f"  Vs,max = {ld['Vs_max']:.4f} ({ld['upper_control']}), Vs,min = {ld['Vs_min_eff']:.4f} ({ld['lower_control']}), 弹性 = {ld['elastic']:.3f}")
    bad = [c for c in r["checks"] if c["status"] == "不合格"]
    warn = [c for c in r["checks"] if c["status"] == "需说明"]
    if bad:
        print("不合格项：")
        for c in bad:
            print("  - " + c["item"] + ": " + c["detail"])
    if warn:
        print("需说明项：")
        for c in warn:
            print("  - " + c["item"] + ": " + c["detail"])
    print(f"输出目录：{os.path.abspath(args.out_dir)}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        print(f"错误：{exc}", file=sys.stderr)
        sys.exit(1)