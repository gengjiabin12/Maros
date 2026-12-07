#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
zfit_massfit.py —— 用 zfit 复刻 fitmasst.c 的质量谱拟合（binned 路线）

数据来源：AnalysisResults.root 里已经分好 bin 的 TH3F（没有逐事件 ntuple），
         所以走 binned：每个 pT bin 切出一个质量谱，做 extended binned likelihood 拟合。

与 fitmasst.c 的差别（有意为之）：
  * 不再"先在侧带拟合背景、再把背景参数钉死"，而是一次性 extended 联合拟合
    signal + background，所有参数自由浮动；
  * 没有 TF1 那种"初值越界 / Power(负数,非整数)=NaN"的坑；
  * 多起点（random restart），取 fmin 最小且收敛的解，专门对付局部最优。

背景模型 --bg：
    fermi     （默认）完全复刻 fitmasst.c 的  h/(1+exp(k(x-x0))) + c + s*x
              用自定义 BasePDF + 解析积分实现；
    chebyshev 用 zfit 自带 Chebyshev 多项式（快，但窗口内有 Fermi 台阶时拟合会变差）。

参数化换算（fitmasst.c 的 CrystalBall 用"拖尾起点 x 坐标"，DoubleCB 用 alpha）：
    alphal = (mu - par[4]) / sigma        alphar = (par[6] - mu) / sigma

依赖：zfit（自带 tensorflow）、uproot、numpy；画图另需 matplotlib + mplhep
安装：
    python3 -m venv ~/zfit-env && source ~/zfit-env/bin/activate
    pip install -U pip zfit uproot matplotlib mplhep
运行：
    python zfit_massfit.py                              # Lambda，26 个 pT bin
    python zfit_massfit.py --particle K0Short --plots
    python zfit_massfit.py --n-restart 5 --minos
"""

import os
os.environ.setdefault("ZFIT_DISABLE_TF_WARNINGS", "1")

import argparse
import csv
import time
from pathlib import Path

import numpy as np

# ===========================================================================
#                              配置区
# ===========================================================================
ANALYSIS_DIR = Path("/home/mima/下载/Macros/analysisresult/753341CLHC25an_pass1_medium")
ROOT_FILE = ANALYSIS_DIR / "AnalysisResults.root"
HIST_DIR = "h-strange-correlation-filter"      # TH3F 所在目录

# 与 fitmasst.c 完全一致的 pT 分段（26 个 bin）
PT_BINS = np.array([0.0, 0.4, 1.0, 1.2, 1.6, 2.0, 2.4, 2.8, 3.2, 3.6, 4.0,
                    4.4, 4.8, 5.2, 5.6, 6.0, 6.5, 7.0, 7.5, 8.0, 9.0, 10.0,
                    11.0, 12.0, 13.0, 14.0, 15.0])

# 每个粒子：要相加的 TH3F 列表、拟合质量窗、初值
PARTICLES = {
    "K0Short": dict(hists=["h3dMassK0Short"], m0=0.49761, window=(0.470, 0.530),
                    sig0=0.0040, sig_lim=(0.0008, 0.0120)),
    "Lambda":  dict(hists=["h3dMassLambda", "h3dMassAntiLambda"], m0=1.11568,
                    window=(1.090, 1.140), sig0=0.0025, sig_lim=(0.0005, 0.0060)),
    "XiMinus": dict(hists=["h3dMassXiMinus", "h3dMassXiPlus"], m0=1.32171,
                    window=(1.295, 1.345), sig0=0.0025, sig_lim=(0.0005, 0.0060)),
    "OmegaMinus": dict(hists=["h3dMassOmegaMinus", "h3dMassOmegaPlus"], m0=1.67245,
                       window=(1.640, 1.700), sig0=0.0025, sig_lim=(0.0005, 0.0060)),
}

CENTRALITY_BINS = (1, 8)     # 对应 fitmasst.c 的 ProjectionY(..., 1, 8)
N_RESTART = 3                # 多起点次数（0 = 只用一次初值）
BG_KIND = "fermi"            # "fermi"（复刻原模型）或 "chebyshev"
BG_ORDER = 1                 # chebyshev 阶数
TOL = 1e-4                   # Minuit 容差
SEED = 12345
MIN_COUNTS = 100             # 计数太少的 pT bin 直接跳过

# ===========================================================================


def _trapz(y, x):
    """NumPy 2.0 把 trapz 改名成 trapezoid，这里做兼容。"""
    fn = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return fn(y, x)


def load_slice(h3, pt_lo, pt_hi, cent_bins):
    """把 TH3F 按 pT∈[pt_lo,pt_hi]、centrality∈cent_bins 投影到质量轴。

    等价于 fitmasst.c 的 inputhist->ProjectionY(name, binleft, binright, 1, 8)，
    但只取"可见"质量 bin（不含质量轴 under/overflow，避免 Entries 虚高）。
    """
    pt_edges = np.asarray(h3.axes[0].edges())
    mass_edges = np.asarray(h3.axes[1].edges())
    vals = h3.values(flow=True)                      # (npt+2, nmass+2, ncent+2)

    bl = int(np.searchsorted(pt_edges, pt_lo + 1e-6, side="right"))   # FindBin 语义
    br = int(np.searchsorted(pt_edges, pt_hi - 1e-6, side="right"))
    bl, br = max(bl, 1), min(br, len(pt_edges) - 1)

    z0, z1 = cent_bins
    counts = vals[bl:br + 1, 1:-1, z0:z1 + 1].sum(axis=(0, 2))
    return np.asarray(counts, dtype=float), mass_edges


def fermi_class(zfit, znp):
    """fitmasst.c 的背景 h/(1+exp(k(x-x0))) + c + s*x，带解析积分。

    两处工程化处理：
      1) 线性项改成 c*(1 + s*u)，u=(x-ref)/half ∈ [-1,1] 且 |s|<0.9，
         这样窗口内背景恒正（原式 c+s*x 在自由拟合时容易变负 → zfit 报 NaN）；
      2) _analytic_integrate 必须用 limits._rect_limits_tf + tensor 运算，
         因为 zfit 内部会用 tf.vectorized_map 批量对每个 bin 积分。
    """
    from zfit.core.space import supports

    def softplus(z):                     # 数值稳定的 ln(1+e^z)
        return znp.maximum(z, 0.0) + znp.log1p(znp.exp(-znp.abs(z)))

    class FermiLinear(zfit.pdf.BasePDF):
        def __init__(self, h, k, x0, c, s, ref, half, obs, extended=None,
                     name="FermiLinear"):
            super().__init__(obs=obs, params={"h": h, "k": k, "x0": x0,
                                              "c": c, "s": s},
                             extended=extended, name=name)
            self._ref = float(ref)
            self._half = float(half)

        def _unnormalized_pdf(self, x, params=None):
            if params is None:
                params = self.params
            xx = zfit.z.unstack_x(x)
            h, k, x0, c, s = (params[p] for p in ("h", "k", "x0", "c", "s"))
            u = (xx - self._ref) / self._half
            return h / (1.0 + znp.exp(k * (xx - x0))) + c * (1.0 + s * u)

        @supports()
        def _analytic_integrate(self, limits, norm):
            params = self.params
            h, k, x0, c, s = (params[p] for p in ("h", "k", "x0", "c", "s"))
            lower, upper = limits._rect_limits_tf
            lower = zfit.z.unstack_x(lower)
            upper = zfit.z.unstack_x(upper)
            ref, half = self._ref, self._half

            def F(x):   # ∫ h/(1+e^{k(x-x0)}) dx = -(h/k)·ln(1+e^{-k(x-x0)})
                return (-(h / k) * softplus(-k * (x - x0))
                        + c * x + c * s * (x - ref) ** 2 / (2.0 * half))

            return F(upper) - F(lower)

    return FermiLinear


def gauss_seed(counts, edges):
    """峰附近的局部矩做种子（用整个窗口的均值会被本底拉偏）。"""
    ctr = 0.5 * (edges[:-1] + edges[1:])
    n = float(counts.sum())
    if n <= 0:
        return dict(mu=ctr[len(ctr) // 2], sigma=0.002, peak=1.0, level=1.0)
    sm = np.convolve(counts, np.ones(5) / 5.0, mode="same")
    ipk = int(np.argmax(sm))
    lo, hi = max(ipk - 6, 0), min(ipk + 7, len(counts))
    c, x = counts[lo:hi], ctr[lo:hi]
    tot = float(c.sum())
    mu = float((c * x).sum() / tot) if tot > 0 else float(ctr[ipk])
    sd = float(np.sqrt(max((c * (x - mu) ** 2).sum() / tot, 1e-8))) if tot > 0 else 0.002
    return dict(mu=mu, sigma=min(max(sd, 5e-4), 0.02),
                peak=max(float(c.sum()), 1.0), level=max(float(np.median(counts)), 1.0))


def build_model(zfit, znp, obs_u, obs_b, cfg, seed, bg_kind, scale=1.0):
    """DoubleCB(信号) + 背景，返回 extended binned model 与参数容器。

    scale：计数缩放因子。所有初值/步长/上限都换算到缩放后的标度，
    否则步长（默认 ~1e-3）相对产额（~1e3）小得离谱，Minuit 的数值梯度会失效
    （表现为 valid=False）。
    """
    m0, s0 = cfg["m0"], cfg["sig0"]
    slo, shi = cfg["sig_lim"]
    win = cfg["window"]
    peak_s = max(seed["peak"] / scale, 1.0)          # 缩放后的峰高
    level_s = max(seed["level"] / scale, 1e-6)       # 缩放后的本底水平
    nbins_fit = max(len(obs_b.binning.edges) - 1, 1)

    def P(name, init, lo, hi, **kw):
        return zfit.Parameter(name, float(np.clip(init, lo, hi)), float(lo), float(hi), **kw)

    mu = P("mu", seed["mu"], m0 - 0.010, m0 + 0.010, step_size=s0 / 10)
    sig = P("sigma", seed["sigma"], slo, shi, step_size=max(seed["sigma"] * 0.2, 1e-5))
    alphal = P("alphal", 1.5, 0.10, 5.0, step_size=0.05)
    nl = P("nl", 3.0, 0.10, 20.0, step_size=0.1)
    alphar = P("alphar", 1.5, 0.10, 5.0, step_size=0.05)
    nr = P("nr", 3.0, 0.10, 20.0, step_size=0.1)
    nsig = P("nsig", peak_s * 0.5, 0.0, 1e10 / scale,
             step_size=max(peak_s * 0.05, 1e-3))
    nbkg = P("nbkg", level_s * nbins_fit * 0.4, 0.0, 1e10 / scale,
             step_size=max(level_s * nbins_fit * 0.05, 1e-3))

    sig_pdf = zfit.pdf.DoubleCB(mu=mu, sigma=sig, alphal=alphal, nl=nl,
                                alphar=alphar, nr=nr, obs=obs_u, extended=nsig)

    extra = {}
    half = 0.5 * (win[1] - win[0])
    if bg_kind == "fermi":
        h = P("bg_h", level_s * 0.5, 0.0, 1e10 / scale,
              step_size=max(level_s * 0.05, 1e-3))
        k = P("bg_k", 100.0, 1.0, 2000.0, step_size=1.0)
        x0 = P("bg_x0", m0, win[0], win[1], step_size=1e-4)
        c = P("bg_c", level_s * 0.5, 0.0, 1e10 / scale,
              step_size=max(level_s * 0.05, 1e-3))
        s = P("bg_s", 0.0, -0.9, 0.9, step_size=0.01)  # |s|<0.9 ⇒ 背景恒正
        bkg_pdf = fermi_class(zfit, znp)(h=h, k=k, x0=x0, c=c, s=s,
                                         ref=m0, half=half,
                                         obs=obs_u, extended=nbkg)
        extra = dict(bg_h=h, bg_k=k, bg_x0=x0, bg_c=c, bg_s=s)
    else:
        # apply_scaling 把 x 映到 [-1,1]，取 |c|<0.9 保证窗口内背景恒正
        coeffs = [P(f"bg_c{i+1}", 0.0, -0.9, 0.9, step_size=0.01)
                  for i in range(BG_ORDER)]
        bkg_pdf = zfit.pdf.Chebyshev(obs=obs_u, coeffs=coeffs, extended=nbkg)
        extra = {f"bg_c{i+1}": c for i, c in enumerate(coeffs)}

    model = zfit.pdf.SumPDF([sig_pdf, bkg_pdf]).to_binned(obs_b)
    limits = dict(mu=(m0 - 0.010, m0 + 0.010), sigma=(slo, shi),
                  nsig=(0.0, 1e10 / scale), nbkg=(0.0, 1e10 / scale))
    if bg_kind == "fermi":
        limits.update(bg_h=(0.0, 1e10 / scale), bg_k=(1.0, 2000.0),
                      bg_x0=(win[0], win[1]),             # 必须与上面建 Parameter 时一致
                      bg_c=(0.0, 1e10 / scale), bg_s=(-0.9, 0.9))
    else:
        limits.update({f"bg_c{i+1}": (-0.9, 0.9) for i in range(BG_ORDER)})
    pars = dict(mu=mu, sigma=sig, alphal=alphal, nl=nl, alphar=alphar, nr=nr,
                nsig=nsig, nbkg=nbkg, bg_extra=extra, limits=limits,
                sig_pdf=sig_pdf, model=model)
    return model, pars


def signal_rms(sig_pdf, lo, hi, npts=20001):
    """信号 PDF 在 [lo,hi] 内的 RMS 宽度，对应 fitmasst.c 的 cb->Variance()。"""
    xs = np.linspace(lo, hi, npts)
    ys = np.asarray(sig_pdf.pdf(xs), dtype=float)
    area = _trapz(ys, xs)
    if not np.isfinite(area) or area <= 0:
        return float("nan")
    w = ys / area
    m = _trapz(w * xs, xs)
    return float(np.sqrt(max(_trapz(w * (xs - m) ** 2, xs), 0.0)))


def get_err(res, herr, param):
    """取对称误差。

    zfit 的结构是两层：
      herr = res.hesse()          -> {param: {'error': ..., 'cl': ...}}
      res.params[param]           -> {'value':..., 'hesse': {'error':...}, 'minos': {...}}
    取不到就返回 nan。
    """
    cands = []
    if isinstance(herr, dict) and param in herr:
        cands.append(herr[param])
    try:
        cands.append(res.params[param])
    except Exception:
        pass
    for c in cands:
        if not isinstance(c, dict):
            continue
        for key in ("error", "hesse", "minos"):
            v = c.get(key)
            if isinstance(v, dict):
                v = v.get("error")
            if v is not None:
                try:
                    return abs(float(v))
                except Exception:
                    pass
    return float("nan")


def main():
    ap = argparse.ArgumentParser(description="zfit binned mass fit (mirrors fitmasst.c)")
    ap.add_argument("--particle", default="Lambda", choices=sorted(PARTICLES))
    ap.add_argument("--n-restart", type=int, default=N_RESTART,
                    help="多起点次数，0 表示只拟合一次")
    ap.add_argument("--bg", default=BG_KIND, choices=["fermi", "chebyshev"],
                    help="背景模型：fermi = 复刻 fitmasst.c；chebyshev = 多项式")
    ap.add_argument("--max-bins", type=int, default=0, help="只跑前 N 个 pT bin（调试）")
    ap.add_argument("--plots", action="store_true", help="为每个 pT bin 存一张拟合图")
    ap.add_argument("--minos", action="store_true", help="额外做 MINOS 非对称误差")
    ap.add_argument("--no-scale", action="store_true",
                    help="不做计数缩放（默认会自动缩放以改善数值条件）")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()

    import zfit
    import zfit.z.numpy as znp
    import uproot

    cfg = PARTICLES[args.particle]
    outdir = Path(args.outdir) if args.outdir else (Path(__file__).resolve().parent / "zfit_out")
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"zfit {zfit.__version__} | 粒子 {args.particle} | 背景 {args.bg} | 文件 {ROOT_FILE.name}")
    f = uproot.open(str(ROOT_FILE))
    h3s = [f[f"{HIST_DIR}/{h}"] for h in cfg["hists"]]
    print("使用直方图:", ", ".join(h.name for h in h3s))

    obs_u = zfit.Space("mass", limits=cfg["window"])
    minimizer = zfit.minimize.Minuit(tol=TOL, verbosity=0)

    rows = []
    nbins = len(PT_BINS) - 1 if args.max_bins <= 0 else min(args.max_bins, len(PT_BINS) - 1)

    for j in range(nbins):
        pt_lo, pt_hi = float(PT_BINS[j]), float(PT_BINS[j + 1])
        counts = None
        for h3 in h3s:
            c, mass_edges = load_slice(h3, pt_lo, pt_hi, CENTRALITY_BINS)
            counts = c if counts is None else counts + c

        if counts.sum() < MIN_COUNTS:
            print(f"  pt[{pt_lo:4.1f},{pt_hi:4.1f}] 计数太少，跳过")
            continue

        # 只保留拟合窗口内的 bin（窗口边界与 bin 边缘对齐）
        e = mass_edges
        i0 = int(np.searchsorted(e, cfg["window"][0] - 1e-9, side="left"))
        i1 = int(np.searchsorted(e, cfg["window"][1] + 1e-9, side="right"))
        w_edges, w_counts = e[i0:i1 + 1], counts[i0:i1]

        obs_b = zfit.Space("mass", binning=zfit.binned.VariableBinning(w_edges, name="mass"))

        # 高统计时参数量级从 1e-3 跨到 1e7，Minuit 的 Hessian 条件数极差
        # （表现为 valid=False、误差=0）。把计数整体除一个常数再拟合：
        # 形状拟合结果完全不变，只是产额按同一因子缩放，数值稳定得多。
        if args.no_scale:
            scale = 1.0
        else:
            peak_ct = max(float(w_counts.max()), 1.0)
            scale = float(10.0 ** max(0, int(np.floor(np.log10(peak_ct))) - 3))
        v_fit = w_counts / scale
        data = zfit.data.BinnedData.from_tensor(space=obs_b, values=v_fit,
                                                variances=w_counts / scale ** 2)

        seed = gauss_seed(w_counts, w_edges)
        model, pars = build_model(zfit, znp, obs_u, obs_b, cfg, seed, args.bg, scale)
        loss = zfit.loss.ExtendedBinnedNLL(model=model, data=data)

        # ---- 多起点：取 fmin 最小且收敛的解 ----
        lim = pars["limits"]

        def sset(name, value, param):
            """把参数设到限值内部（zfit 拒绝正好落在边界上或越界的值）。"""
            lo, hi = lim[name]
            m = 1e-6 * (hi - lo)
            v = float(min(max(value, lo + m), hi - m))
            try:
                param.set_value(v, clip=True)     # 万一还是越界就让 zfit 自己夹住
            except TypeError:
                param.set_value(v)

        best, best_state = None, None
        rng = np.random.default_rng(SEED + j)
        for itry in range(max(args.n_restart, 0) + 1):
            if itry > 0:
                sset("mu", rng.uniform(cfg["m0"] - 0.004, cfg["m0"] + 0.004), pars["mu"])
                sset("sigma", rng.uniform(*cfg["sig_lim"]), pars["sigma"])
                sset("nsig", seed["peak"] * rng.uniform(0.1, 3.0), pars["nsig"])
                sset("nbkg", seed["level"] * len(w_counts) * rng.uniform(0.1, 2.0),
                     pars["nbkg"])
                for name, p in pars["bg_extra"].items():
                    sset(name, float(p.value().numpy()) * rng.uniform(0.3, 3.0)
                         + rng.uniform(-0.5, 0.5) * seed["level"], p)
            t0 = time.time()
            try:
                res = minimizer.minimize(loss)
            except Exception as exc:          # 某个起点跑飞（如 FailMinimizeNaN）不影响其它起点
                print(f"  pt[{pt_lo:4.1f},{pt_hi:4.1f}] try {itry}: "
                      f"异常 {type(exc).__name__}")
                continue
            dt = time.time() - t0
            if res.converged and np.isfinite(res.fmin) and (best is None or res.fmin < best.fmin):
                best = res
                best_state = {k: float(pars[k].value().numpy())
                              for k in ("mu", "sigma", "nsig", "nbkg")}
                best_state.update({k: float(p.value().numpy())
                                   for k, p in pars["bg_extra"].items()})
            print(f"  pt[{pt_lo:4.1f},{pt_hi:4.1f}] try {itry}: conv={res.converged} "
                  f"fmin={res.fmin:12.1f} ({dt:.1f}s)")

        if best is None:
            print(f"  pt[{pt_lo:4.1f},{pt_hi:4.1f}] 所有起点都没收敛，跳过")
            continue

        # 把最优解写回参数，重跑一次拿最终结果与误差
        for k, v in best_state.items():
            (pars[k] if k in pars else pars["bg_extra"][k]).set_value(v)
        best_res = minimizer.minimize(loss)
        herr = {}
        for meth in ("hesse_np", "hesse"):   # minuit 协方差偶尔失败 → 退回 hesse_np/hesse
            try:
                herr = best_res.hesse(method=meth) or {}
            except Exception as exc:
                print(f"  (hesse({meth}) 失败: {type(exc).__name__})")
            if herr:
                break
        if args.minos:
            try:
                best_res.errors()
                herr = best_res.params
            except Exception as exc:
                print(f"  (MINOS 失败，回退 Hesse: {exc})")

        # 观测 vs 模型期望 → Pearson chi2（用真实标度计算，缩放不改变物理结果）
        mc = np.asarray(model.counts(data), dtype=float).ravel() * scale
        npar = sum(1 for p in model.get_params() if p.floating)
        chi2 = float(np.sum((w_counts - mc) ** 2 / np.maximum(mc, 1e-12)))
        ndf = len(w_counts) - npar

        row = dict(
            particle=args.particle, pt_lo=pt_lo, pt_hi=pt_hi, bg=args.bg,
            n_entries=int(round(float(counts.sum()))), n_fit_bins=len(w_counts),
            mean=float(pars["mu"].value().numpy()), mean_err=get_err(best_res, herr, pars["mu"]),
            sigma=float(pars["sigma"].value().numpy()), sigma_err=get_err(best_res, herr, pars["sigma"]),
            rms_width=signal_rms(pars["sig_pdf"], *cfg["window"]),
            nsig=float(pars["nsig"].value().numpy()) * scale,
            nsig_err=get_err(best_res, herr, pars["nsig"]) * scale,
            nbkg=float(pars["nbkg"].value().numpy()) * scale,
            nbkg_err=get_err(best_res, herr, pars["nbkg"]) * scale,
            scale=scale,
            chi2_ndf=chi2 / ndf if ndf > 0 else float("nan"),
            valid=bool(best_res.valid), converged=bool(best_res.converged),
            fmin=float(best_res.fmin),
        )
        rows.append(row)
        print(f"  ==> mean={row['mean']:.5f}±{row['mean_err']:.5f}  "
              f"sigma={row['sigma']:.5f}±{row['sigma_err']:.5f}  "
              f"Nsig={row['nsig']:.0f} Nbg={row['nbkg']:.0f} "
              f"chi2/ndf={row['chi2_ndf']:.2f} valid={row['valid']}")

        if args.plots:
            try:
                import matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                import mplhep
                fig, ax = plt.subplots(figsize=(6, 4.5))
                mplhep.histplot(data.to_hist(), ax=ax, label="data")
                mplhep.histplot(model.to_hist(), ax=ax, histtype="step", label="fit")
                ax.set_xlabel("$m$ (GeV/$c^2$)")
                ax.set_ylabel("Counts / bin")
                ax.set_title(f"{args.particle}  {pt_lo:.1f} < $p_T$ < {pt_hi:.1f} GeV/$c$"
                             f"   $\\chi^2$/ndf={row['chi2_ndf']:.2f}")
                ax.legend()
                fig.tight_layout()
                fig.savefig(outdir / f"{args.particle}_pt{j}_fit.png", dpi=110)
                plt.close(fig)
            except Exception as exc:
                print(f"  (画图失败: {exc})")

    if not rows:
        print("没有任何 bin 成功拟合")
        return

    csv_path = outdir / f"zfit_results_{args.particle}_{args.bg}.csv"
    with open(csv_path, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    print(f"\n结果已写入 {csv_path}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, axs = plt.subplots(1, 3, figsize=(15, 4.2))
        ptc = 0.5 * (np.array([r["pt_lo"] for r in rows]) + np.array([r["pt_hi"] for r in rows]))
        axs[0].errorbar(ptc, [r["mean"] for r in rows],
                        yerr=[r["mean_err"] for r in rows], fmt="o", ms=4)
        axs[0].axhline(cfg["m0"], ls="--", c="r")
        axs[0].set_ylabel("mean (GeV/$c^2$)")
        axs[1].errorbar(ptc, [r["sigma"] for r in rows],
                        yerr=[r["sigma_err"] for r in rows], fmt="o", ms=4)
        axs[1].set_ylabel("$\\sigma$ (GeV/$c^2$)")
        axs[2].errorbar(ptc, [r["chi2_ndf"] for r in rows], fmt="o", ms=4)
        axs[2].axhline(1, ls="--", c="r")
        axs[2].set_ylabel("$\\chi^2$/ndf")
        for a in axs:
            a.set_xlabel("$p_T$ (GeV/$c$)")
            a.grid(alpha=.3)
        fig.suptitle(f"{args.particle} (zfit, binned, bg={args.bg})")
        fig.tight_layout()
        png = outdir / f"{args.particle}_{args.bg}_summary.png"
        fig.savefig(png, dpi=120)
        print(f"汇总图已写入 {png}")
    except Exception as exc:
        print(f"(汇总图失败: {exc})")


if __name__ == "__main__":
    main()
