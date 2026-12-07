#include "Plotter.h"
#include <TCanvas.h>
#include <TFile.h>
#include <TH2.h>
#include <TString.h>
#include <TSystem.h>
#include <iostream>

// ===========================================================================
//  compareme.c
//
//  把 MixCorrected 里的
//        fHistMixed_<particle>_pt<iPt>_ptTrigg<iPtTriggMixed>
//  除以 Convolution 里的
//        fHistConvolution2d<particle>_<region>_pt<iPtAsso>_PtTriggerbin<iPtTriggerBin>
//
//  按要求：只对 pt 循环；粒子固定 K0Short；Convolution 的 trigger bin 固定 2。
//  输出的二维比值图保存到  <basedir>/MixCorrected/
//
//  两个文件的命名/索引规则不同（已按文件内容核对）：
//    * MixCorrected : fHistMixed_K0Short_pt{1..9}_ptTrigg1        (pt 从 1 起)
//    * Convolution  : fHistConvolution2dK0Short_Signal_pt{0..8}_PtTriggerbin2  (pt 从 0 起)
//    所以 conv_pt = mixed_pt - ptOffset。
// ===========================================================================

void compareme() {
  const TString basedir = "/home/mima/下载/Macros/analysisresult/774850ctLHC26a5a_gp_2025_v10";
  const TString particle = "K0Short";
  const TString region = "Signal"; // Convolution 里的 region：Signal / Bg
  Double_t ptBins[] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};
  // 两个文件的 trigger 后缀不一样（MixCorrected 里只有 ptTrigg1）
  const int iPtTriggMixed = 1;
  const int iPtTriggerBin = 2; // 用户指定：PtTriggerbin2

  // 索引偏移：MixCorrected pt = 1..9，Convolution pt = 0..8
  const int ptOffset = 1;
  const int iPtFirst = 1;
  const int iPtLast = 9;

  const TString mixFile = Form("%s/MixCorrected/%s/Default/MixCorrected_%s_%s_MB.root",
                               basedir.Data(), particle.Data(), region.Data(), particle.Data());
  const TString convFile = Form("%s/Convolution_PtTrigger%d.root", basedir.Data(), iPtTriggerBin);

  TFile *fMix = TFile::Open(mixFile);
  if (!fMix || fMix->IsZombie()) {
    std::cerr << "[compareme] 打不开 " << mixFile << std::endl;
    return;
  }
  TFile *fConv = TFile::Open(convFile);
  if (!fConv || fConv->IsZombie()) {
    std::cerr << "[compareme] 打不开 " << convFile << std::endl;
    return;
  }

  const TString outdir = Form("%s/MixCorrected", basedir.Data());
  gSystem->mkdir(outdir, kTRUE);

  int nDone = 0;
  for (int iPt = iPtFirst; iPt <= iPtLast; iPt++) {
    const TString mixName = Form("fHistMixed_%s_pt%d_ptTrigg%d",
                                 particle.Data(), iPt, iPtTriggMixed);
    const TString convName = Form("fHistConvolution2d%s_%s_pt%d_PtTriggerbin%d",
                                  particle.Data(), region.Data(), iPt - ptOffset, iPtTriggerBin);

    TH2D *hMix = (TH2D *)fMix->Get(mixName);
    if (!hMix) {
      std::cerr << "[compareme] 缺 " << mixName << "，跳过" << std::endl;
      continue;
    }
    TH2D *hConv = (TH2D *)fConv->Get(convName);
    if (!hConv) {
      std::cerr << "[compareme] 缺 " << convName << "，跳过" << std::endl;
      continue;
    }
    if (hMix->GetNbinsX() != hConv->GetNbinsX() || hMix->GetNbinsY() != hConv->GetNbinsY()) {
      std::cerr << "[compareme] " << mixName << " 与 " << convName
                << " binning 不一致，跳过" << std::endl;
      continue;
    }

    // ---- Mixed / Convolution ----
    TH2D *hRatio = (TH2D *)hMix->Clone(Form("hRatio_%s_pt%d_ptTrigg%d",
                                            particle.Data(), iPt, iPtTriggMixed));
    hRatio->Divide(hConv);

    TCanvas *can = Plotter::CreateCanvas(Form("can_%s_pt%d", particle.Data(), iPt), 850, 750);
    Plotter::Set2DHistAxes(hRatio, "#Delta#eta", "#Delta#varphi", "Mixed / Convolution",
                           Form("%s, %g < #font[52]{p}_{T}^{assoc} < %g GeV/#font[52]{c} (PtTrigger 8-15)",
                                particle.Data(), ptBins[iPt - 1], ptBins[iPt]));
    hRatio->SetStats(kFALSE);
    hRatio->Draw("surf1");

    const TString out = Form("%s/compareme_%s_pt%d_ptTrigg%d.png",
                             outdir.Data(), particle.Data(), iPt, iPtTriggMixed);
    can->SaveAs(out);
    std::cout << "[compareme] " << mixName << " / " << convName << "  ->  " << out << std::endl;
    nDone++;
    delete can;
  }

  std::cout << "[compareme] 共输出 " << nDone << " 张图，目录 " << outdir << std::endl;
}
