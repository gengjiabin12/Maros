#ifndef ROBUSTFIT_H
#define ROBUSTFIT_H
// ===========================================================================
//  RobustFit.h —— 让 ROOT 拟合更稳定、更不容易卡在局部最优的小工具
//
//  只依赖 ROOT 自带组件（Minuit2 在任何 ROOT 里都有），不需要额外安装库。
//
//  核心思路（同一个拟合做「多起点 + 分级下降」）：
//    ① 用调用者的初值：Simplex 粗搜 -> Migrad 精修；
//    ② 在参数允许范围内随机重启若干次，每次同样 Simplex + Migrad；
//    ③ 只保留「有效 + 收敛 + 协方差矩阵可信」且目标函数值(chi2/NLL)最小的那次；
//    ④ 从该最优解出发，用调用者给的选项（可含 E 做 MINOS）做最后一次拟合。
//
//  为什么有用：
//    * 局部最优：随机多起点能把大部分「坏盆地」跳出去；
//    * 初值差/越界：Simplex 对糟糕初值远没有 Migrad 敏感；
//    * 收敛不到：全局提高 Minuit2 strategy 与容差/迭代上限。
//
//  用法：
//      #include "RobustFit.h"
//      RobustFit::ConfigureMinuit2();                        // 宏开头调一次
//      TFitResultPtr r = RobustFit::Fit(h, func, "RQNS", 8, 0.5);
//      RobustFit::PrintResult("combinedFit", r);
//      if (!RobustFit::IsGood(r)) { ...失败处理... }
//
//  说明：
//    * 拟合范围：本工具不做特殊处理。请把范围设到 TF1 自身（TF1 构造函数或
//      SetRange），并在 option 里带 'R'；否则用直方图当前范围。
//    * 固定参数（FixParameter）不会被重启扰动；浮动的有限制参数在 [lo,hi] 内
//      均匀重启，无限制参数按 |p| 做高斯抖动。
//    * GeneticMinimizer（MathMore 的遗传算法，可选）见文件末尾，默认不自动调用。
// ===========================================================================

#include <TF1.h>
#include <TH1.h>
#include <TFitResult.h>
#include <TFitResultPtr.h>
#include <TMath.h>
#include <TRandom3.h>
#include <TString.h>
#include <Math/MinimizerOptions.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

// 若环境里带 MathMore 的 GeneticMinimizer 头文件，则额外提供 GeneticFit()。
// （头文件存在只说明「可能可用」，是否真能跑还取决于 libMathMore 是否装载。）
#if defined(__has_include)
#  if __has_include("Math/GeneticMinimizer.h")
#    define ROBUSTFIT_HAS_GENETIC 1
#  endif
#endif

namespace RobustFit {

// ---------------------------------------------------------------------------
// 0) 全局 Minuit2 设置：strategy 2 + 更严容差 + 更大迭代上限
// ---------------------------------------------------------------------------
inline void ConfigureMinuit2(int strategy = 2, double tolerance = 0.01,
                             int maxCalls = 500000, int printLevel = -1)
{
   ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");
   ROOT::Math::MinimizerOptions::SetDefaultStrategy(strategy);
   ROOT::Math::MinimizerOptions::SetDefaultTolerance(tolerance);
   ROOT::Math::MinimizerOptions::SetDefaultMaxFunctionCalls(maxCalls);
   ROOT::Math::MinimizerOptions::SetDefaultMaxIterations(maxCalls);
   ROOT::Math::MinimizerOptions::SetDefaultPrintLevel(printLevel);
}

// 参数是否被 FixParameter() 固定。
// ROOT 约定：上下限相等即为固定；而 (0,0) 表示「没有限制」而不是固定。
// 所以「把参数固定到 0」这一种情况会被误判成自由参数，此时请用 Fit() 的
// skip 参数把它显式排除。
inline bool IsFixed(TF1 *f, int i)
{
   double lo = 0., hi = 0.;
   f->GetParLimits(i, lo, hi);
   return (lo == hi) && (lo != 0. || hi != 0.);
}

inline void GetPars(TF1 *f, std::vector<double> &p)
{
   p.resize((size_t)f->GetNpar());
   for (int i = 0; i < f->GetNpar(); ++i)
      p[(size_t)i] = f->GetParameter(i);
}

inline void SetPars(TF1 *f, const std::vector<double> &p)
{
   for (size_t i = 0; i < p.size(); ++i)
      f->SetParameter((int)i, p[i]);
}

// 随机重启：有限制参数在 [lo,hi] 内均匀取值；无限制参数按 |p| 高斯抖动。
inline void RandomRestart(TF1 *f, TRandom3 &rnd, double jitter = 0.5,
                          const std::vector<int> &skip = std::vector<int>())
{
   for (int i = 0; i < f->GetNpar(); ++i) {
      if (IsFixed(f, i))
         continue;
      if (std::find(skip.begin(), skip.end(), i) != skip.end())
         continue;
      double lo = 0., hi = 0.;
      f->GetParLimits(i, lo, hi);
      if (hi > lo) {
         f->SetParameter(i, lo + (hi - lo) * rnd.Rndm());
      } else {
         double p = f->GetParameter(i);
         double s = (std::fabs(p) > 0.) ? std::fabs(p) : 1.0;
         f->SetParameter(i, p + jitter * s * rnd.Gaus(0., 1.));
      }
   }
}

// 拟合结果是否可信：拿到结果 + 有效 + 收敛(status==0) + 协方差矩阵可用
inline bool IsGood(const TFitResultPtr &r)
{
   if (!r.Get())
      return false;
   if (!r->IsValid())
      return false;
   if (r->Status() != 0)
      return false;
   if (r->CovMatrixStatus() < 2) // 2=made pos-def, 3=accurate
      return false;
   return true;
}

inline void PrintResult(const char *tag, const TFitResultPtr &r, TF1 *f = nullptr)
{
   std::cout << "[RobustFit] " << (tag ? tag : "") << " : ";
   if (!r.Get()) {
      std::cout << "没有 TFitResult（Fit 选项里需要 S）" << std::endl;
      return;
   }
   std::cout << "valid=" << r->IsValid()
             << " status=" << r->Status()
             << " covStatus=" << r->CovMatrixStatus()
             << " minFcn=" << r->MinFcnValue()
             << " chi2=" << r->Chi2()
             << " ndf=" << r->Ndf();
   if (r->Ndf() > 0)
      std::cout << " chi2/ndf=" << r->Chi2() / r->Ndf();
   std::cout << std::endl;
   if (f) {
      for (int i = 0; i < f->GetNpar(); ++i)
         std::cout << "      par[" << i << "] = " << f->GetParameter(i)
                   << " +/- " << f->GetParError(i) << std::endl;
   }
}

// ---------------------------------------------------------------------------
// 1) 多起点稳健拟合
//    nRestart : 随机重启次数（总共做 nRestart+1 次搜索；越大越稳越慢）
//    jitter   : 无限制参数的抖动幅度（相对大小）
//    skip     : 不参与重启扰动的参数下标
//    simplex  : 每次 Migrad 前是否先用 Simplex 粗搜（推荐 true）
// ---------------------------------------------------------------------------
inline TFitResultPtr Fit(TH1 *h, TF1 *f, Option_t *option = "RQNS",
                         int nRestart = 8, double jitter = 0.5,
                         const std::vector<int> &skip = std::vector<int>(),
                         unsigned seed = 12345, bool simplex = true)
{
   if (!h || !f) {
      std::cerr << "[RobustFit] 空指针，无法拟合" << std::endl;
      return TFitResultPtr();
   }

   // 搜索阶段用安静选项；必须带 S 才能拿回 TFitResult
   TString probe = option;
   probe.ToUpper();
   if (!probe.Contains("S"))
      probe += "S";
   if (!probe.Contains("Q"))
      probe += "Q";

   std::vector<double> start;
   GetPars(f, start);

   TRandom3 rnd(seed);
   std::vector<double> bestPars = start;
   double bestFcn = std::numeric_limits<double>::infinity();
   int bestTry = -1, nGood = 0;

   for (int itry = 0; itry <= nRestart; ++itry) {
      SetPars(f, start);
      if (itry > 0)
         RandomRestart(f, rnd, jitter, skip);

      if (simplex) { // 先粗搜：对坏初值不敏感，能跳出浅的局部极小
         ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Simplex");
         h->Fit(f, probe);
      }
      // 再精修
      ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");
      TFitResultPtr r = h->Fit(f, probe);

      if (IsGood(r)) {
         ++nGood;
         double fcn = r->MinFcnValue();
         if (fcn < bestFcn) {
            bestFcn = fcn;
            GetPars(f, bestPars);
            bestTry = itry;
         }
      }
   }

   // 从最优起点出发，用调用者原本的选项做最终拟合（误差/MINOS 都来自这一次）
   SetPars(f, (bestTry >= 0) ? bestPars : start);
   TString finalOpt = option;
   TString finalChk = finalOpt;
   finalChk.ToUpper();
   if (!finalChk.Contains("S"))
      finalOpt += "S";
   ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2", "Migrad");
   TFitResultPtr res = h->Fit(f, finalOpt);

   std::cout << "[RobustFit] " << f->GetName() << " : 搜索 " << (nRestart + 1)
             << " 次, 成功收敛 " << nGood << " 次, 最优来自第 " << bestTry
             << " 次, 最优 minFcn = " << bestFcn << std::endl;
   return res;
}

// ---------------------------------------------------------------------------
// 2) 可选：MathMore 的遗传算法（全局搜索），只在显式调用时使用。
//    需要 ROOT 带 libMathMore；若不可用会回退到上面的多起点 Migrad。
// ---------------------------------------------------------------------------
#ifdef ROBUSTFIT_HAS_GENETIC
inline TFitResultPtr GeneticFit(TH1 *h, TF1 *f, Option_t *option = "RQNS",
                                int nRestart = 4, unsigned seed = 12345)
{
   try {
      TString probe = option;
      probe.ToUpper();
      if (!probe.Contains("S"))
         probe += "S";
      if (!probe.Contains("Q"))
         probe += "Q";
      ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Genetic");
      h->Fit(f, probe);
   } catch (...) {
      std::cerr << "[RobustFit] GeneticMinimizer 不可用，回退到多起点 Migrad" << std::endl;
   }
   return Fit(h, f, option, nRestart, 0.3, std::vector<int>(), seed, false);
}
#endif

} // namespace RobustFit

#endif // ROBUSTFIT_H
