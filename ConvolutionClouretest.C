#include "Plotter.h"
#include <TAxis.h>
#include <TCanvas.h>
#include <TF1.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <THn.h>
#include <TLegend.h>
#include <TPaveText.h>
#include <cmath>
#include <vector>

// ---------------------------------------------------------------------------
// 归一化：把 Δφ 方向 away side 半区平均值归一到 1。
// 输出直方图的轴顺序不固定，按轴宽度自动判断哪条是 Δφ（跨 ~2π）。
// ---------------------------------------------------------------------------
void ScaleMixing(TH2 *histMix) {
  TAxis *axX = histMix->GetXaxis();
  TAxis *axY = histMix->GetYaxis();
  const Bool_t phiOnX = (axX->GetXmax() - axX->GetXmin()) > (axY->GetXmax() - axY->GetXmin());
  TAxis *axPhi = phiOnX ? axX : axY;
  TAxis *axEta = phiOnX ? axY : axX;

  const Int_t nPhiBins = axPhi->GetNbins();
  const Int_t binEta0 = axEta->FindBin(0.);
  Double_t scale = 0.;

  for (Int_t iBinPhi = nPhiBins / 2; iBinPhi < nPhiBins; iBinPhi++) {
    scale += phiOnX ? histMix->GetBinContent(iBinPhi + 1, binEta0)
                    : histMix->GetBinContent(binEta0, iBinPhi + 1);
  }
  scale = scale / (nPhiBins / 2);

  if (scale != 0)
    histMix->Scale(1.0 / scale);
};

int IsAtEdge(TH1F *hist, float value) {
  int returnValue = -1;
  for (Int_t ii = 1; ii < hist->GetNbinsX() + 1; ii++) {
    if (TMath::Abs(hist->GetBinLowEdge(ii) - value) < 1e-6)
      returnValue = ii; // returns bin if at edge
  }
  return returnValue;
};

// 轴角色判定：跨 ~2π 的那条是 φ，另一条是 η / Δη
Bool_t PhiOnX2D(TH2 *h) {
  return (h->GetXaxis()->GetXmax() - h->GetXaxis()->GetXmin()) >
         (h->GetYaxis()->GetXmax() - h->GetYaxis()->GetXmin());
}

// 一个值映射到 bin：正好落在 bin 边界上时对半分给相邻两 bin。
// 必须这么做——输入 η/φ 的 bin 宽和输出 Δη/Δφ 的 bin 宽往往成整数倍，
// 大量差值恰好落在边界上，[0] 不分的话浮点噪声会随机决定落哪边，结果出现锯齿。
int SplitBinsOf(const TAxis *ax, double v, int b[2], double w[2]) {
  Bool_t atEdge = kFALSE;
  for (Int_t i = 1; i <= ax->GetNbins() + 1; i++) {
    if (TMath::Abs(ax->GetBinLowEdge(i) - v) < 1e-6) {
      atEdge = kTRUE;
      break;
    }
  }
  if (atEdge) {
    b[0] = ax->FindBin(v + 1e-3);
    w[0] = 0.5;
    b[1] = ax->FindBin(v - 1e-3);
    w[1] = 0.5;
    return 2;
  }
  b[0] = ax->FindBin(v);
  w[0] = 1.0;
  return 1;
}

void ConvolutionClouretest(Int_t iPtTrigger = 2, TString analysisfile = "783156CTLHC26a5a_gp_2025_v10") {
  TString dir = "/home/mima/下载/Macros/analysisresult/";
  TString analysisFilePath = dir + analysisfile;
  TFile *fFile = new TFile(Form("%s/AnalysisResults.root", analysisFilePath.Data()));
  std::regex re(R"(id(.*))");
  std::smatch match;
  std::string idStr = "";
  std::string str = analysisfile.Data();
  if (std::regex_search(str, match, re))
    idStr = std::string("_") + match[1].str();

  TDirectoryFile *my_dir = (TDirectoryFile *)fFile->Get("h-strange-correlation");
  TFile *fFile2 = nullptr;

  TString particle[8] = {"Pion", "K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus"};
  TString histTrigger = "fHist3dTrigger";
  TString particle1[8] = {"Pion", "K_{S}^{0}", "#Lambda", "#bar{#Lambda}", "Xi^{-}", "#Xi^{+}", "#Omega^{-}", "#Omega^{+}"};
  TString histAsso[8] = {"hPion", "hK0ShortEtaVsPtVsPhi", "hK0ShortEtaVsPtVsPhiBg", "hAntiLambda", "hXiMinus", "hXiPlus", "hOmegaMinus", "hOmegaPlus"};
  TString histmix[8] = {"fHist5d2pcMixedPions", "fHist5d2pcMixedK0Short", "fHist5d2pcMixedLambda", "fHist5d2pcMixedAntiLambda", "fHist5d2pcMixedXiMinus", "fHist5d2pcMixedXiPlus", "fHist5d2pcMixedOmegaMinus", "fHist5d2pcMixedOmegaPlus"};
  TString histsame[8] = {"fHist5d2pcPions", "fHist5d2pcK0Short", "fHist5d2pcLambda", "fHist5d2pcAntiLambda", "fHist5d2pcXiMinus", "fHist5d2pcXiPlus", "fHist5d2pcOmegaMinus", "fHist5d2pcOmegaPlus"};
  Int_t ptTriggerEdge[] = {2, 4, 8, 15, 100};
  TString ptTriggerBinRange[4] = {"2-4", "4-8", "8-15", "15-100"};
  TString ptBinRange[9] = {"0-1", "1-2", "2-3", "3-4", "4-6", "6-8", "8-10", "10-12", "12-15"};
  TString region[] = {"Signal", "Signal", "Bg"};
  const Int_t particles = 3;
  const Int_t nPtBins = 9;
  TH2 *fHistTrigger;
  TH2 *fHistAsso[particles];
  TH2F *fHistConvolution[particles][nPtBins];
  TH2 *fHistConvolutionMix[particles][nPtBins];
  TH2F *fHistConvolutionSame[particles][nPtBins];
  TH2F *fHistCorrected[particles][nPtBins];
  Double_t ptBins[nPtBins + 1] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};

  bool Closuretest = true;
  bool needExpanded = false;
  TFile *fFile3 = new TFile("/home/mima/下载/Macros/analysisresult/758813CPPrefLHC25aq_pass1_medium/AnalysisResults.root");
  THnF *same1 = fFile3 ? (THnF *)fFile3->Get(Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region[0].Data(), particle[2].Data())) : nullptr;
  TH1C *axisoriginalDeltaphi = (TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hDeltaPhiAxis", idStr.c_str()));
  TH1C *axisoriginalDeltaeta = (TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hDeltaEtaAxis", idStr.c_str()));
  if (!axisoriginalDeltaphi || !axisoriginalDeltaeta) {
    std::cerr << "Error: 找不到 hDeltaPhiAxis / hDeltaEtaAxis" << std::endl;
    return;
  }
  int nDeltaPhiBins = axisoriginalDeltaphi->GetXaxis()->GetNbins();
  int nDeltaEtaBins = axisoriginalDeltaeta->GetXaxis()->GetNbins();
  if (same1 && same1->GetAxis(0)->GetNbins() != axisoriginalDeltaphi->GetXaxis()->GetNbins() && !Closuretest) {
    needExpanded = true;
    fFile2 = new TFile(Form("%s/AnalysisResults_Default_Expanded.root", analysisFilePath.Data()));
  }
  TFile *fFileNew = TFile::Open(Form("%s/Convolution_PtTrigger%d.root", analysisFilePath.Data(), iPtTrigger), "RECREATE");

  // ---- 重分 bin 因子（只作用一次）----
  // η 轴 128 -> 16 (bin 宽 0.1，与输出 Δη 轴一致)；φ 轴 72 -> 18
  const Int_t rebinEta = 8;
  const Int_t rebinPhi = 4;

  // -------------------------------------------------------------------------
  // trigger：ClosureTest/hTrigger 是 4 维 THnF(pT, η, centrality, φ)
  // 注意 Projection(a,b) 的 X 轴取【第二个】参数；这里用 (3,1) 得到 X=η, Y=φ。
  // 后面仍然用 PhiOnX2D() 按宽度复核，避免记错。
  // -------------------------------------------------------------------------
  THnF *trigger = (THnF *)my_dir->Get("ClosureTest/hTrigger");
  if (!trigger) {
    std::cerr << "Error: 找不到 ClosureTest/hTrigger" << std::endl;
    return;
  }
  Plotter::SetFullRange(trigger);
  trigger->GetAxis(0)->SetRangeUser(ptTriggerEdge[iPtTrigger], ptTriggerEdge[iPtTrigger + 1]);
  fHistTrigger = (TH2 *)((TH3F *)trigger->Projection(3, 1))->Clone("trigEtaPhi");
  {
    // 重分 bin —— 只在循环外做一次（原来放在粒子循环里会被反复 rebin）
    const Bool_t ph = PhiOnX2D(fHistTrigger);
    const int nbEta = ph ? fHistTrigger->GetNbinsY() : fHistTrigger->GetNbinsX();
    const int nbPhi = ph ? fHistTrigger->GetNbinsX() : fHistTrigger->GetNbinsY();
    if (nbEta % rebinEta == 0 && nbPhi % rebinPhi == 0) {
      if (ph)
        fHistTrigger->Rebin2D(rebinPhi, rebinEta);
      else
        fHistTrigger->Rebin2D(rebinEta, rebinPhi);
    } else {
      std::cerr << "[warn] trigger 不能重分 bin" << std::endl;
    }
    std::cout << "[trig] " << fHistTrigger->GetNbinsX() << "x" << fHistTrigger->GetNbinsY()
              << (ph ? " (X=phi,Y=eta)" : " (X=eta,Y=phi)")
              << " 积分=" << fHistTrigger->Integral() << std::endl;
  }
  fHistTrigger->Write();

  for (int iregion = 1; iregion < 2; iregion++) {
    for (int iPart = 1; iPart < particles + 1; iPart++) {
      TH3F *asso = (TH3F *)my_dir->Get(Form("ClosureTest/h%s", particle[iPart].Data()));
      if (!asso) {
        std::cerr << "Error: Could not retrieve histogram " << histAsso[iPart].Data() << std::endl;
        continue;
      }
      Plotter::SetFullRange(asso);

      for (int iPtAsso = 0; iPtAsso < nPtBins; iPtAsso++) {
        THnF *mix;
        if (needExpanded)
          mix = (THnF *)fFile2->Get(Form("Same_%s_Signal_Expanded", particle[iPart].Data()));
        else
          mix = (THnF *)fFile->Get(Form("h-strange-correlation%s/ClosureTest/sameEvent/%s", idStr.c_str(), particle[2].Data()));
        if (!mix) {
          std::cerr << "Error: Could not retrieve histogram " << histmix[iPart].Data() << std::endl;
          continue;
        }

        // ---- 输出二维：借 sameEvent 的 binning（X=Δη, Y=Δφ），先清零 ----
        fHistConvolutionMix[iPart - 1][iPtAsso] = (TH2 *)mix->Projection(0, 1);
        fHistConvolutionMix[iPart - 1][iPtAsso]->SetName(Form("Mixed_%s_Expanded_%i", particle[iPart].Data(), iPtAsso));
        TH2 *hOut = fHistConvolutionMix[iPart - 1][iPtAsso];
        for (int i = 1; i <= hOut->GetNbinsX(); i++)
          for (int j = 1; j <= hOut->GetNbinsY(); j++)
            hOut->SetBinContent(i, j, 0);

        // ---- 关联粒子的 pT 切片：用 ptBins 边界（原来 iPtAsso+1 取 2 个 bin 且错位）----
        asso->GetXaxis()->SetRange(1, asso->GetXaxis()->GetNbins());
        asso->GetYaxis()->SetRange(1, asso->GetYaxis()->GetNbins());
        asso->GetZaxis()->SetRange(1, asso->GetZaxis()->GetNbins());
        int assoBinPtLeft = asso->GetXaxis()->FindBin(ptBins[iPtAsso]);
        int assoBinPtRight = asso->GetXaxis()->FindBin(ptBins[iPtAsso + 1]);
        if (assoBinPtRight <= assoBinPtLeft)
          assoBinPtRight = assoBinPtLeft + 1;
        asso->GetXaxis()->SetRange(assoBinPtLeft, assoBinPtRight);

        // assoc 的 (η, φ)：z 轴是 φ，Project3D("zy") → X=y=η, Y=z=φ
        // （Project3D 会按 "源名_yz" 之类复用同名对象，所以立刻 Clone 成唯一名字）
        fHistAsso[iPart - 1] = (TH2 *)((TH3F *)asso->Project3D("zy"))->Clone(Form("assoEtaPhi_%s_pt%d", particle[iPart].Data(), iPtAsso));
        asso->GetXaxis()->SetRange(1, asso->GetXaxis()->GetNbins());

        {
          const Bool_t ph = PhiOnX2D(fHistAsso[iPart - 1]);
          const int nbEta = ph ? fHistAsso[iPart - 1]->GetNbinsY() : fHistAsso[iPart - 1]->GetNbinsX();
          const int nbPhi = ph ? fHistAsso[iPart - 1]->GetNbinsX() : fHistAsso[iPart - 1]->GetNbinsY();
          if (nbEta % rebinEta == 0 && nbPhi % rebinPhi == 0) {
            if (ph)
              fHistAsso[iPart - 1]->Rebin2D(rebinPhi, rebinEta);
            else
              fHistAsso[iPart - 1]->Rebin2D(rebinEta, rebinPhi);
          }
        }
        fHistAsso[iPart - 1]->Write();

        fHistConvolution[iPart - 1][iPtAsso] = new TH2F(Form("fHistConvolution_%s_pt%i", particle[iPart].Data(), iPtAsso),
                                                        "fHistConvolution", nDeltaEtaBins, -1.60, 1.60,
                                                        nDeltaPhiBins, -TMath::PiOver2(), 3 * TMath::PiOver2());

        // ---------------- 二维卷积 ----------------
        // C(Δη,Δφ) = Σ_{ηT,φT} Σ_{ηA,φA} T(ηT,φT)·A(ηA,φA)
        //               · δ(Δη-(ηT-ηA)) · δ(Δφ-wrap(φT-φA))
        TH2 *hTrig = fHistTrigger;
        TH2 *hAsso = fHistAsso[iPart - 1];
        const Bool_t phT = PhiOnX2D(hTrig), phA = PhiOnX2D(hAsso), phO = PhiOnX2D(hOut);
        TAxis *axEtaT = phT ? hTrig->GetYaxis() : hTrig->GetXaxis();
        TAxis *axPhiT = phT ? hTrig->GetXaxis() : hTrig->GetYaxis();
        TAxis *axEtaA = phA ? hAsso->GetYaxis() : hAsso->GetXaxis();
        TAxis *axPhiA = phA ? hAsso->GetXaxis() : hAsso->GetYaxis();
        TAxis *axEtaO = phO ? hOut->GetYaxis() : hOut->GetXaxis();
        TAxis *axPhiO = phO ? hOut->GetXaxis() : hOut->GetYaxis();

        // 按 (iEta, iPhi) 取内容，自动处理轴顺序
        auto Cont2 = [](TH2 *h, Bool_t phiOnX, int iEta, int iPhi) {
          return phiOnX ? h->GetBinContent(iPhi, iEta) : h->GetBinContent(iEta, iPhi);
        };

        const double phiLo = axPhiO->GetXmin(), phiHi = axPhiO->GetXmax();
        const double twoPi = 2. * TMath::Pi();
        const Int_t nX = hOut->GetNbinsX(), nY = hOut->GetNbinsY();
        std::vector<double> acc((nX + 2) * (nY + 2), 0.0);

        for (Int_t ib1 = 1; ib1 <= axEtaT->GetNbins(); ib1++) {
          for (Int_t ic1 = 1; ic1 <= axPhiT->GetNbins(); ic1++) {
            const double wT = Cont2(hTrig, phT, ib1, ic1);
            if (wT == 0.)
              continue;
            for (Int_t ib2 = 1; ib2 <= axEtaA->GetNbins(); ib2++) {
              const double dEta = axEtaT->GetBinCenter(ib1) - axEtaA->GetBinCenter(ib2);
              int eb[2];
              double ew[2];
              const int nE = SplitBinsOf(axEtaO, dEta, eb, ew);
              for (Int_t ic2 = 1; ic2 <= axPhiA->GetNbins(); ic2++) {
                const double wA = Cont2(hAsso, phA, ib2, ic2);
                if (wA == 0.)
                  continue;
                double dPhi = axPhiT->GetBinCenter(ic1) - axPhiA->GetBinCenter(ic2);
                while (dPhi < phiLo) // Δφ 缠回输出窗口（跨 2π）
                  dPhi += twoPi;
                while (dPhi >= phiHi)
                  dPhi -= twoPi;
                int pb[2];
                double pw[2];
                const int nP = SplitBinsOf(axPhiO, dPhi, pb, pw);
                for (int ie = 0; ie < nE; ie++) {
                  if (eb[ie] < 1 || eb[ie] > axEtaO->GetNbins())
                    continue;
                  for (int ip = 0; ip < nP; ip++) {
                    // Δφ 轴是循环的：越界的那一半绕回另一端
                    int bphi = pb[ip];
                    if (bphi < 1)
                      bphi += axPhiO->GetNbins();
                    if (bphi > axPhiO->GetNbins())
                      bphi -= axPhiO->GetNbins();
                    if (bphi < 1 || bphi > axPhiO->GetNbins())
                      continue;
                    const int ix = phO ? bphi : eb[ie];
                    const int iy = phO ? eb[ie] : bphi;
                    acc[iy * (nX + 2) + ix] += wT * wA * ew[ie] * pw[ip];
                  }
                }
              }
            }
          }
        }

        // 写回：输出直方图 + 未归一化的 fHistConvolution
        double sum = 0.;
        for (Int_t ix = 1; ix <= nX; ix++)
          for (Int_t iy = 1; iy <= nY; iy++) {
            const double v = acc[iy * (nX + 2) + ix];
            hOut->SetBinContent(ix, iy, v);
            sum += v;
            const Int_t be = phO ? iy : ix; // Δη
            const Int_t bp = phO ? ix : iy; // Δφ
            if (be <= fHistConvolution[iPart - 1][iPtAsso]->GetNbinsX() &&
                bp <= fHistConvolution[iPart - 1][iPtAsso]->GetNbinsY())
              fHistConvolution[iPart - 1][iPtAsso]->SetBinContent(be, bp, v);
          }
        std::cout << "  [conv] " << particle[iPart].Data() << " pt" << iPtAsso
                  << " 总权重=" << sum << std::endl;

        ScaleMixing(hOut);
        hOut->Write(Form("fHistConvolution2d%s_%s_pt%i_PtTriggerbin%i", particle[iPart].Data(), region[iregion].Data(), iPtAsso, iPtTrigger));
      }
    }
  }
  fFileNew->Close();
}
