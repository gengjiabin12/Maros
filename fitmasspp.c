#include "Plotter.h"
#include <TCanvas.h>
#include <TF1.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TMath.h>
#include <iostream>

// 全局变量：存储水晶球的峰值位置(mean)和宽度(sigma)，用于背景区域判断
// （ROOT拟合中无法直接在函数内访问其他参数，需用全局变量传递）
Double_t mean = 0.0;
Double_t sigma = 1.0;
Double_t BackgroundFuncNr(const Double_t *x, const Double_t *par) {
  return par[9] / (1.0 + TMath::Exp(-par[10] * (x[0] - par[11]))) + par[12] - par[9] + par[13] * x[0];
}
Double_t BackgroundFuncR(const Double_t *x, const Double_t *par) {
  if (x[0] > par[7] && x[0] < par[8]) {
    TF1::RejectPoint();
    return 0;
  }
  Double_t BackgroundFuncNrvalue = BackgroundFuncNr(x, par);
  return BackgroundFuncNrvalue;
}
// 1. 水晶球函数（信号部分，与之前一致）
// 参数：par[0]=振幅, par[1]=均值μ, par[2]=宽度σ, par[3]=左侧n, (mu-par[4])/sigma=左侧α, par[5]=右侧n, (mu+par[6])/sigma=右侧α
Double_t CrystalBall(Double_t *x, Double_t *par) {
  Double_t mu = par[1];             // 峰位置（mean）
  Double_t sigma = par[2];          // 峰宽度（sigma）
  Double_t six_sigma = 6.0 * sigma; // 6σ边界

  // 左侧拖尾：x < 左侧拖尾起始位置
  if (x[0] < par[4]) {
    Double_t d = (par[4] - mu) / sigma;
    Double_t a = TMath::Power(par[3] / d, -par[3]) * TMath::Exp(-d * d / 2.0);
    Double_t b = par[3] / d + d;
    return par[0] * a * TMath::Power(b - (x[0] - mu) / sigma, par[3]);
  }
  // 右侧拖尾：x > 右侧拖尾起始位置
  else if (x[0] > par[6]) {
    Double_t c = (par[6] - mu) / sigma;
    Double_t a = TMath::Power(-par[5] / c, -par[5]) * TMath::Exp(-c * c / 2.0);
    Double_t b = -par[5] / c - c;
    return par[0] * a * TMath::Power(b + (x[0] - mu) / sigma, par[5]);
  }
  // 中间高斯部分：左侧拖尾起始 ≤ x ≤ 右侧拖尾起始
  else {
    Double_t delta = (x[0] - mu) / sigma;
    return par[0] * TMath::Exp(-delta * delta / 2.);
  }
}

Double_t CrystalBallPlusQuadratic(Double_t *x, Double_t *par) {
  Double_t crystalBallValue = CrystalBall(x, par) + BackgroundFuncNr(x, par); // 水晶球函数
  return crystalBallValue;
}
void fitmasspp() {
  string dir = "/home/mima/下载/Macros/analysisresult/758813CPPrefLHC25aq_pass1_medium/";
  string name = "AnalysisResults.root";
  // string name = "AnalysisResults.root";
  string filename = dir + name;
  int particleBegin = 1;
  int particleEnd = 2;
  TString sDir(dir);
  int isPPRef = sDir.Contains("ppref", TString::kIgnoreCase) ? 1 : 0;

  TString histinput[7] = {"h3dMassK0Short", "h3dMassLambda", "h3dMassAntiLambda", "h3dMassXiMinus", "h3dMassXiPlus", "h3dMassOmegaMinus", "h3dMassOmegaPlus"};
  TString histoutput[7] = {"histMassK0Short_", "histMassLambda_", "histMassAntiLambda_", "histMassXiMinus_", "histMassXiPlus_", "histMassOmegaMinus_", "histMassOmegaPlus_"};
  TString meanName[7] = {"hK0ShortMean", "hLambdaMean", "hAntiLambdaMean", "hXiMinusMean", "hXiPlusMean", "hOmegaMinusMean", "hOmegaPlusMean"};
  TString widthName[7] = {"hK0ShortWidth", "hLambdaWidth", "hAntiLambdaWidth", "hXiMinusWidth", "hXiPlusWidth", "hOmegaMinusWidth", "hOmegaPlusWidth"};
  TString Name[7] = {"K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus"};

  double peakPosition[7][26] = {
      0,
  };
  double peakWidth[7][26] = {
      0,
  };
  double uncertaintyMean[7][26] = {
      0,
  };
  double uncertaintyWidth[7][26] = {
      0,
  };
  double par1, par2, par3, par4, par5, par6, par7, par8, par9, par10, par11, par12 = 0;
  int signalsideband[2] = {4, 5};
  double parametermean0[7] = {0.495, 1.114, 1.114, 1.32095, 1.32095, 1.67197, 1.67177};
  double parametermean1[7] = {0.000160, 0.000314, 0.000314, 0.00006717, 0.00006717, 0.00, 0.0000586867};
  double parametermean2[7] = {-0.03, 0.140, 0.140, -0.00169506, -0.00169506, -0.01296, -0.0135192};
  double parametermean3[7] = {3.06, 11.9, 11.9, 1.28465, 1.28465, 1.89985, 2.04057};
  float rlEdge[2][2][3][2] = {{{{0.45, 0.54}, {1.091, 1.138}, {1.1, 1.13}}, {{0.4, 0.594}, {1.079, 1.158}, {0.02, 0.02}}},  // pbpb
                              {{{0.45, 0.54}, {1.091, 1.138}, {1.1, 1.13}}, {{0.4, 0.594}, {1.079, 1.158}, {0.02, 0.02}}}}; // pp
  float rlgaus[3][2] = {{0.48, 0.51}, {1.1, 1.14}, {1.1, 1.14}};
  const Int_t nPtBins = 26;
  float ptBins[nPtBins + 1] = {0.0f, 0.4f, 1.f, 1.2f, 1.6f, 2.0f, 2.4f, 2.8f, 3.2f, 3.6f, 4.0f, 4.4f, 4.8f, 5.2f, 5.6f, 6.0f, 6.5f, 7.0f, 7.5f, 8.0f, 9.0f, 10.0f, 11.0f, 12.0f, 13.0f, 14.0f, 15.0f};
  Int_t ptBinsInt[nPtBins + 1] = {0, 1, 2, 3, 4, 6, 8};
  // get the inputhists from the .root file.
  TFile *f = new TFile(filename.c_str());
  if (!f || f->IsZombie()) {
    std::cerr << "Error: 无法打开文件 " << filename << std::endl;
    return;
  }
  TDirectoryFile *my_dir = (TDirectoryFile *)f->Get("h-strange-correlation-filter");
  if (!my_dir) {
    std::cerr << "Error: 无法在文件 " << filename
              << " 中找到目录 'h-strange-correlation-filter'" << std::endl;
    return;
  }

  // create a .root file to save the outputhists.
  TFile *file_Tuple = new TFile(Form("%stuple_apass5k0s.root", dir.c_str()), "update");
  for (int i = particleBegin; i < particleEnd; i++) {
    TH3F *inputhist;
    if (i == 0) {
      inputhist = (TH3F *)my_dir->Get(histinput[i]);
    } else {
      TH3F *inputhist1 = (TH3F *)my_dir->Get(histinput[i + 1]);
      inputhist = (TH3F *)my_dir->Get(histinput[i]);
      inputhist->Add(inputhist1, 1);
    }
    for (int j = 2; j < 19; j++) {
      TCanvas *cf = new TCanvas();
      // cf->SetLogy();
      TString histnum = histoutput[i] + (j + 1);
      float r = rlEdge[isPPRef][0][i][0] - (rlEdge[isPPRef][0][i][0] - rlEdge[isPPRef][1][i][0]) * j / 19;
      float l = rlEdge[isPPRef][0][i][1] + (rlEdge[isPPRef][1][i][1] - rlEdge[isPPRef][0][i][1]) * j / 19;
      float rlwidth = 0.00 * (l - r);

      int binleft = inputhist->GetXaxis()->FindBin(ptBins[j] + 1e-6);
      int binright = inputhist->GetXaxis()->FindBin(ptBins[j + 1] - 1e-6);
      TH1D *histout = inputhist->ProjectionY(histnum, binleft, binright, 1, 8);
      histout->Sumw2();
      histout->SetEntries(histout->Integral(1, histout->GetNbinsX()));
      Plotter::SetFullRange(histout);
      histout->SetTitle(Form("Invariant Mass of %s Pt:%.1f-%.1fGev/c", Name[i].Data(), ptBins[j], ptBins[j + 1]));
      histout->GetYaxis()->SetTitle("Counts");
      histout->GetXaxis()->SetRangeUser(r, l);
      // histout->SetStats(0);
      histout->SetMarkerStyle(20);
      gStyle->SetEndErrorSize(2);
      histout->SetLineWidth(1);
      histout->Draw("PE1");

      double h = histout->GetMaximum() - histout->GetMinimum();
      double shift = 0;
      TF1 *combinedFit = new TF1("combinedFit", CrystalBallPlusQuadratic, r, l, 14);
      TF1 *cb = new TF1("cb", "CrystalBall", r - shift, l + shift, 7);
      TF1 *bg = new TF1("bg", "BackgroundFuncR", r - shift, l + shift, 14);
      TF1 *bg1 = new TF1("bg1", "[9]/(1.0+exp((-[10])*(x-[11])))+[12]-[9]+x*[13]", r - shift, l + shift);
      TF1 *gaus = new TF1("gaus", "[0]+[3]*exp(-((x-[4])*(x-[4]))/(2*[5]*[5]))", rlgaus[i][0], rlgaus[i][1]);
      gaus->SetParameter(3, 0.8 * h);
      gaus->SetParameter(5, 0.0003);
      gaus->SetParLimits(4, rlEdge[isPPRef][0][i][0], rlEdge[isPPRef][0][i][1]);
      gaus->SetParLimits(5, 0, 0.06);
      histout->Fit("gaus", "N", "", rlgaus[i][0], rlgaus[i][1]);
      gaus->SetLineColor(kGreen);
      // gaus->Draw("same");

      double mg = gaus->GetParameter(4);
      double sgm = gaus->GetParameter(5);
      double left = mg - (7.) * sgm;
      double right = mg + (9.) * sgm;
      double par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.14)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.01;
      std::cout << "par13: " << par13 << std::endl;
      double par11shift = 0.015 / (19 * (j + 1));
      bg->FixParameter(7, left);
      bg->FixParameter(8, right);
      // bg->SetParLimits(9, 0.5 * histout->GetBinContent(histout->GetXaxis()->FindBin(left)), 2 * histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
      bg->SetParameter(9, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
      switch (j) {
      case 2:
        bg->SetParLimits(10, 400, 600);
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        bg->SetParLimits(11, 1.108, 1.12);
        bg->SetParameter(13, par13);
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.9 * par13, 1.1 * par13),
                           TMath::Max(0.9 * par13, 1.1 * par13)); // 先排序
        }
        break;
      case 3:
        // bg->SetParLimits(10, 500, 600);
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        // bg->SetParLimits(11, 1.05, 1.12);
        bg->SetParameter(13, par13);
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.9 * par13, 1.1 * par13),
                           TMath::Max(0.9 * par13, 1.1 * par13)); // 先排序
        }
        break;
      case 4:
        bg->SetParLimits(10, 300, 500);
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        bg->SetParLimits(11, 1.09, 1.12);
        bg->SetParameter(13, par13);
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.9 * par13, 1.1 * par13),
                           TMath::Max(0.9 * par13, 1.1 * par13)); // 先排序
        }
        break;
      case 13: {
        bg->SetParameter(10, 450);
        bg->SetParLimits(10, 150, 500);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        bg->SetParLimits(11, 1.09, 1.12);
        par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.15)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.02;
        bg->SetParameter(13, par13);
        // if (TMath::Abs(par13) > 1e-12) {
        //   bg->SetParLimits(13, TMath::Min(0.8 * par13, 1.2 * par13),
        //                    TMath::Max(0.8 * par13, 1.2 * par13)); // 先排序
        // }
      } break;
      case 15: {
        bg->SetParameter(10, 450);
        bg->SetParLimits(10, 150, 500);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        bg->SetParLimits(11, 1.09, 1.12);
        par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.15)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.02;
        bg->SetParameter(13, par13);
        // if (TMath::Abs(par13) > 1e-12) {
        //   bg->SetParLimits(13, TMath::Min(0.8 * par13, 1.2 * par13),
        //                    TMath::Max(0.8 * par13, 1.2 * par13)); // 先排序
        // }
      } break;
      case 16: {
        bg->SetParameter(10, 450);
        bg->SetParLimits(10, 150, 500);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        bg->SetParLimits(11, 1.09, 1.12);
        par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.15)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.02;
        bg->SetParameter(13, par13);
        // if (TMath::Abs(par13) > 1e-12) {
        //   bg->SetParLimits(13, TMath::Min(0.8 * par13, 1.2 * par13),
        //                    TMath::Max(0.8 * par13, 1.2 * par13)); // 先排序
        // }
      } break;
      case 17: {
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        // bg->SetParLimits(11, 1.05, 1.12);
        par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.15)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.02;
        bg->SetParameter(13, par13);
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.8 * par13, 1.2 * par13),
                           TMath::Max(0.8 * par13, 1.2 * par13)); // 先排序
        }
      } break;
      case 18: {
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        // bg->SetParLimits(11, 1.05, 1.12);
        par13 = (histout->GetBinContent(histout->GetXaxis()->FindBin(1.15)) - histout->GetBinContent(histout->GetXaxis()->FindBin(1.13))) / 0.02;
        bg->SetParameter(13, par13);
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.8 * par13, 1.2 * par13),
                           TMath::Max(0.8 * par13, 1.2 * par13)); // 先排序
        }
      } break;
      default:
        bg->SetParameter(10, 450);
        bg->SetParameter(12, histout->GetBinContent(histout->GetXaxis()->FindBin(right)));
        bg->SetParameter(11, 1.11);
        // bg->SetParLimits(11, 1.05, 1.12);
        bg->SetParameter(13, par13);
        break;
        if (TMath::Abs(par13) > 1e-12) {
          bg->SetParLimits(13, TMath::Min(0.9 * par13, 1.1 * par13),
                           TMath::Max(0.9 * par13, 1.1 * par13)); // 先排序
        }
      }

      bg->SetRange(r, l);
      histout->Fit("bg", "Nr", "", r - shift, l + shift);
      bg1->SetLineColor(kBlue);
      bg1->SetParameter(9, bg->GetParameter(9));
      bg1->SetParameter(10, bg->GetParameter(10));
      bg1->SetParameter(11, bg->GetParameter(11));
      bg1->SetParameter(12, bg->GetParameter(12));
      bg1->SetParameter(13, bg->GetParameter(13));
      bg1->Draw("same");
      switch (j) {
      case 13:
        combinedFit->SetParameter(0, gaus->GetParameter(3));
        combinedFit->SetParameter(1, mg);
        combinedFit->SetParameter(2, gaus->GetParameter(5));
        combinedFit->SetParameter(3, -8);
        combinedFit->SetParameter(4, mg - 3 * sgm);
        combinedFit->SetParameter(5, -100);
        combinedFit->SetParameter(6, mg + 3 * sgm);
        combinedFit->SetParLimits(0, 0.9 * (gaus->GetParameter(0) + gaus->GetParameter(3)), 1.2 * (gaus->GetParameter(0) + gaus->GetParameter(3)));
        // combinedFit->SetParLimits(1, mg - 0.5 * sgm, mg + 0.5 * sgm);
        // combinedFit->SetParLimits(2, 0.7 * sgm, 1.3 * sgm);
        // combinedFit->SetParLimits(3, -1, 0);
        // combinedFit->SetParLimits(4, mg - 4 * sgm, mg - 0.1 * sgm);
        // combinedFit->SetParLimits(5, -100, 0);
        // combinedFit->SetParLimits(6, mg + 0.1 * sgm, mg + 4 * sgm);
        combinedFit->FixParameter(9, bg->GetParameter(9));
        combinedFit->FixParameter(10, bg->GetParameter(10));
        combinedFit->FixParameter(11, bg->GetParameter(11));
        combinedFit->FixParameter(12, bg->GetParameter(12));
        combinedFit->FixParameter(13, bg->GetParameter(13));
        break;
      default:
        combinedFit->SetParameter(0, gaus->GetParameter(3));
        combinedFit->SetParameter(1, mg);
        combinedFit->SetParameter(2, gaus->GetParameter(5));
        combinedFit->SetParameter(3, -10);
        combinedFit->SetParameter(4, mg - 3 * sgm);
        combinedFit->SetParameter(5, -100);
        combinedFit->SetParameter(6, mg + 3 * sgm);
        // combinedFit->SetParLimits(0, 0.9 * (gaus->GetParameter(0) + gaus->GetParameter(3)), 1.2 * (gaus->GetParameter(0) + gaus->GetParameter(3)));
        // combinedFit->SetParLimits(1, mg - 0.5 * sgm, mg + 0.5 * sgm);
        // combinedFit->SetParLimits(2, 0.7 * sgm, 1.3 * sgm);
        combinedFit->SetParLimits(3, -143, -2);
        // combinedFit->SetParLimits(4, mg - 4 * sgm, mg - 0.1 * sgm);
        combinedFit->SetParLimits(5, -100, -2);
        // combinedFit->SetParLimits(6, mg + 0.1 * sgm, mg + 4 * sgm);
        combinedFit->FixParameter(9, bg->GetParameter(9));
        combinedFit->FixParameter(10, bg->GetParameter(10));
        combinedFit->FixParameter(11, bg->GetParameter(11));
        combinedFit->FixParameter(12, bg->GetParameter(12));
        combinedFit->FixParameter(13, bg->GetParameter(13));
        break;
      }

      combinedFit->SetNpx(1000);
      histout->Fit("combinedFit", "MESN", "", r, l);
      // combinedFit 由宏内 C++ 函数构造，存进文件后无法重新求值；
      // 改为把曲线采样成 TGraph（纯数据点）再画：重开文件/缩放时不需要 Cling。
      TGraph *gComb = new TGraph(combinedFit->GetNpx());
      for (int ip = 0; ip < combinedFit->GetNpx(); ++ip) {
        double gx = r + (l - r) * ip / (combinedFit->GetNpx() - 1);
        gComb->SetPoint(ip, gx, combinedFit->Eval(gx));
      }
      gComb->SetLineColor(combinedFit->GetLineColor());
      gComb->SetLineWidth(combinedFit->GetLineWidth());
      gComb->Draw("L same");
      for (int i = 0; i < 7; i++) {
        cb->SetParameter(i, combinedFit->GetParameter(i));
      }
      // cb->Draw("same");
      float chisq = combinedFit->GetChisquare();
      float ndf = combinedFit->GetNDF();

      par1 = combinedFit->GetParameter(1);
      par2 = combinedFit->GetParameter(2);
      par4 = combinedFit->GetParameter(4);
      par6 = combinedFit->GetParameter(6);
      TLine *rl = new TLine(left, 0, left, 10e8);
      TLine *ll = new TLine(right, 0, right, 10e8);
      ll->Draw("same");
      rl->Draw("same");

      // save the parameters we get from the fit before.
      peakPosition[i][j] = combinedFit->GetParameter(1);
      uncertaintyMean[i][j] = combinedFit->GetParError(1);
      double rms = cb->Variance(r - shift, l + shift);
      rms = sqrt(rms);
      uncertaintyWidth[i][j] = combinedFit->GetParError(2);
      peakWidth[i][j] = rms;
      float combinedFitIntegral = histout->Integral(histout->GetXaxis()->FindBin(peakPosition[i][j] - signalsideband[0] * peakWidth[i][j]), histout->GetXaxis()->FindBin(peakPosition[i][j] + signalsideband[0] * peakWidth[i][j]));
      float bg1Integral = histout->Integral(histout->GetXaxis()->FindBin(peakPosition[i][j] - (signalsideband[0] + signalsideband[1]) * peakWidth[i][j]), histout->GetXaxis()->FindBin(peakPosition[i][j] - signalsideband[1] * peakWidth[i][j])) + histout->Integral(histout->GetXaxis()->FindBin(peakPosition[i][j] + signalsideband[1] * peakWidth[i][j]), histout->GetXaxis()->FindBin(peakPosition[i][j] + (signalsideband[0] + signalsideband[1]) * peakWidth[i][j]));
      float bg1Integralsignal = bg1->Integral(peakPosition[i][j] - signalsideband[0] * peakWidth[i][j], peakPosition[i][j] + signalsideband[0] * peakWidth[i][j]);
      float signalOverBackground = combinedFitIntegral / bg1Integral;
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave, 42, 0.04, 0, 0, 15, 0, 0.15, 0.35, 0.65, 0.80);
      pave->SetTextSize(0.04);
      pave->AddText(Form("Signal:(-%i,%i) #sigma", signalsideband[0], signalsideband[0]));
      pave->AddText(Form("Background:(-%i,-%i)#cup(%i,%i) #sigma", signalsideband[0] + signalsideband[1], signalsideband[0], signalsideband[0], signalsideband[0] + signalsideband[1]));
      // pave->AddText(Form("Pt: %.1f-%.1f GeV/c", ptBins[j], ptBins[j + 1]));
      pave->AddText(Form("Chi2/NDf = %.1f", chisq / ndf));
      pave->AddText(Form("Signal/Background(sidebands) = %.2f", signalOverBackground));
      pave->AddText(Form("Background(signal)/Background(sidebands) = %.2f", bg1Integralsignal / bg1Integral / histout->GetBinWidth(1)));
      pave->Draw("same");
      TH1D *hFill[3];
      for (int irange = 0; irange < 3; irange++) {
        int l;
        int r;
        if (irange == 0) {
          l = -signalsideband[0] - signalsideband[1];
          r = -signalsideband[1];
        } else if (irange == 1) {
          l = -signalsideband[0];
          r = signalsideband[0];
        } else {
          l = signalsideband[1];
          r = signalsideband[0] + signalsideband[1];
        }
        hFill[irange] = (TH1D *)histout->Clone("hFill");
        hFill[irange]->GetXaxis()->SetRangeUser(peakPosition[i][j] + l * peakWidth[i][j],
                                                peakPosition[i][j] + r * peakWidth[i][j]);
        if (irange != 1)
          hFill[irange]->SetFillColor(kBlue);
        else
          hFill[irange]->SetFillColor(kPink);
        hFill[irange]->SetFillStyle(3004);
        hFill[irange]->Draw("HIST F SAME");
      }
      TLegend *leg = new TLegend(0.65, 0.75, 0.88, 0.88);
      leg->AddEntry(hFill[2], "Background", "f"); // 蓝色线 = 信号
      leg->SetFillStyle(3004);
      leg->SetBorderSize(0);
      leg->SetTextSize(0.04);
      leg->AddEntry(hFill[1], "Signal", "f"); // 蓝色线 = 信号
      leg->SetFillStyle(3004);
      leg->SetBorderSize(0);
      leg->SetTextSize(0.04);
      // leg->AddEntry(h_bg, "Background", "f"); // 蓝色块 = 背景
      leg->Draw();

      cf->Write(histnum);
      TString outputfilename = TString::Format("%sPlots/Fits/%s/%s%d.png", dir.c_str(), histinput[i].Data(), histoutput[i].Data(), j);
      cf->SaveAs(outputfilename);
      delete cf;
    }
  }

  TF1 *meanfitK0 = new TF1("meanfitK0", "[0]+[1]*x+[2]*exp(-[3]*x)", 0.01, 14.9);
  TF1 *widthfitK0 = new TF1("widthfitK0", "[0]+[1]*x", 0, 15);
  TF1 *widthfit = new TF1("widthfit", "[0]+[1]*x+[2]*exp(-[3]*x)", 0, 15);
  TF1 *meanfit = new TF1("meanfit", "[0]+[1]*x+[2]*exp(-[3]*x)", 0, 15);
  TF1 *meanfitnew = new TF1("meanfitnew", "[0]+[1]*x", 0, 15);
  double x[20], y[20], z[20], errors[20] = {0};

  for (int k = particleBegin; k < particleEnd; k++) {
    TCanvas *cm = new TCanvas("c", "", 900, 530);
    TH1D *gr2 = new TH1D("Width", "", nPtBins, ptBins);
    for (int num2 = 0; num2 < 26; num2++) {
      gr2->SetBinContent(num2 + 1, peakWidth[k][num2]);
      // gr2->SetBinError(num2 + 1, uncertaintyWidth[k][num2]);
    }
    // gr2->SetMarkerColor(4);
    gr2->SetMarkerStyle(20);
    gr2->SetTitle(widthName[k]);

    // gr2->SetLineColor(0);
    // gr2->RemovePoint(0);
    // widthfit->SetParameters(parameterwidth0[k], parameterwidth1[k], parameterwidth2[k], parameterwidth3[k]);
    gr2->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
    gr2->GetYaxis()->SetTitle("#sigma (GeV/c^{2})");
    // gr2->Fit("widthfit", "w", "", 0, 15);
    gr2->SetStats(kFALSE);
    gr2->GetXaxis()->SetRangeUser(1, 8);
    gr2->SetLineWidth(1);
    gr2->Draw("P");

    TPaveText *pave = new TPaveText();
    Plotter::SetPaveText(pave, 42, 0.04, 0, 0, 15, 0, 0.15, 0.35, 0.65, 0.80);
    pave->SetTextSize(0.04);
    pave->Draw("same");
    gr2->Write(widthName[k]);

    cm->SaveAs(Form("%sPlots/Fits/%s/%sWidth.png", dir.c_str(), histinput[k].Data(), Name[k].Data()));
    delete cm;
  }

  for (int k = particleBegin; k < particleEnd; k++) {
    TCanvas *c = new TCanvas("c", "", 900, 530);
    TH1D *gr = new TH1D("Mean", "", nPtBins, ptBins);
    meanfit->SetParameters(parametermean0[k], parametermean1[k], parametermean2[k], parametermean3[k]);
    // meanfit->SetParLimits(1,0,1);
    for (int num = 0; num < 26; num++) {
      gr->SetBinContent(num + 1, peakPosition[k][num]);
      // gr->SetBinError(num + 1, uncertaintyMean[k][num]);
    }
    // gr2->SetMarkerColor(4);
    gr->GetXaxis()->SetRangeUser(1, 8);
    gr->SetMarkerStyle(20);
    gr->SetTitle(meanName[k]);
    // gr2->SetLineColor(0);
    // gr->RemovePoint(0);

    gr->GetXaxis()->SetTitle("#it{p}_{T} (GeV/c)");
    gr->GetYaxis()->SetTitle("Mean(GeV/c^{2})");
    if (k == 3 | k == 4) {
      gr->SetMinimum(0.44);
      gr->SetMaximum(0.55);
    }
    // gr->Fit("meanfitK0", "WL", "", 0.1, 14.9);
    // TF1 *funBack = new TF1("Back", "[0]", 0, 15);
    // for (int k = 0; k < 1; k++)
    // {
    //   funBack->SetParameter(k, 0.497611);
    // }
    // funBack->SetLineWidth(4);
    // funBack->SetLineColor(kViolet + 1);
    // funBack->SetLineStyle(2);
    // funBack->Draw("same");
    gr->SetStats(kFALSE);

    TPaveText *pave = new TPaveText();
    Plotter::SetPaveText(pave, 42, 0.04, 0, 0, 15, 0, 0.15, 0.35, 0.55, 0.85);
    pave->SetTextSize(0.04);
    // gr->GetYaxis()->SetRangeUser(0.9 * gr->GetMinimum(), 1.1 * gr->GetMaximum());
    // pave->AddText("K_{S}^{0}");
    // pave->AddText("");
    // pave->AddText(Form("par0: %f +/- %f ", meanfitK0->GetParameter(0), meanfitK0->GetParError(0)));
    // pave->AddText(Form("par1: %f +/- %f ", meanfitK0->GetParameter(1), meanfitK0->GetParError(1)));
    gr->SetLineWidth(1);
    gr->Draw("P");
    pave->Draw("same");
    gr->Write(meanName[k]);

    c->SaveAs(Form("%sPlots/Fits/%s/%s_mean.png", dir.c_str(), histinput[k].Data(), Name[k].Data()));
    delete c;
  }

  file_Tuple->Close();
}