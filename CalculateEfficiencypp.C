#include <THn.h>
#include <THnBase.h>
#include "Plotter.h"
#include <TFile.h>
#include <TFrame.h>
#include <TH3.h>
#include <TSystem.h>
#include <iostream>

// ---------------------------------------------------------------------------
// 找出 pT / eta 所在维度（按轴范围判断，不依赖命名习惯）
//   pT : 一直延伸到几十 GeV
//   eta: 跨过 0 且很窄（区别于 phi [0,2pi] 和 centrality [0,100]）
// ---------------------------------------------------------------------------
bool FindPtEtaDims(THnBase *thn, int &dPt, int &dEta) {
  dPt = dEta = -1;
  if (!thn)
    return false;
  for (int d = 0; d < thn->GetNdimensions(); ++d) {
    TAxis *ax = thn->GetAxis(d);
    if (!ax)
      continue;
    const double lo = ax->GetXmin();
    const double hi = ax->GetXmax();
    if (dPt < 0 && hi > 5.)
      dPt = d;
    else if (dEta < 0 && lo < 0. && hi > 0. && hi < 2.)
      dEta = d;
  }
  return (dPt >= 0 && dEta >= 0);
}

// 把产生层面的直方图统一变成和 reco 一致的 (X = pT, Y = eta) 二维
//   TH3F  : Project3D("yx")  —— 例：GeneratedWithPV/h* 是 (pT, eta, centrality)，
//                               第三维是 cent 不是 phi，这里正好把它求和掉
//   TH2F  : 直接使用
//   THnF  : Projection(dPt, dEta)
TH2 *ToEtaPt2D(TObject *obj, const char *tag) {
  if (!obj) {
    std::cerr << "[skip] 找不到 " << tag << std::endl;
    return nullptr;
  }
  if (obj->InheritsFrom(TH3::Class()))
    return (TH2 *)((TH3 *)obj)->Project3D("yx");
  if (obj->InheritsFrom(TH2::Class()))
    return (TH2 *)obj;
  if (obj->InheritsFrom(THnBase::Class())) {
    THnBase *thn = (THnBase *)obj;
    for (int d = 0; d < thn->GetNdimensions(); ++d) {
      TAxis *ax = thn->GetAxis(d);
      if (ax)
        ax->SetRange(1, ax->GetNbins());
    }
    int dPt = -1, dEta = -1;
    if (!FindPtEtaDims(thn, dPt, dEta)) {
      std::cerr << "[skip] " << tag << " 里找不到 pT/eta 轴" << std::endl;
      return nullptr;
    }
    return (TH2 *)thn->Projection(dPt, dEta); // Projection(a,b): a->X, b->Y
  }
  std::cerr << "[skip] " << tag << " 的类型 " << obj->ClassName() << " 暂不支持" << std::endl;
  return nullptr;
}

void CalculateEfficiencypp(Int_t part = 0) {
  TString name[] = {"Trigger", "K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus", "Pion"};
  TString finalNames[] = {"h", "K_{S}^{0}", "#Lambda", "#bar{#Lambda}", "#Xi^{-}", "#Xi^{+}", "#Omega^{-}", "#Omega^{+}", "#pi^{+}+#pi^{-}"};
  TString dir = "/home/mima/下载/Macros/analysisresult";
  TString analysisfile = "/773641MCLHC25b4b6";
  TString analysisFilePath = dir + analysisfile;
  const TString effDir = analysisFilePath + "/eff";
  gSystem->mkdir(effDir, kTRUE);

  TFile *fFile = new TFile(Form("%s/AnalysisResults.root", analysisFilePath.Data()));
  if (!fFile || fFile->IsZombie()) {
    std::cerr << "[ERROR] 打不开 " << Form("%s/AnalysisResults.root", analysisFilePath.Data()) << std::endl;
    return;
  }

  for (part = 0; part <= 3; part++) {
    const double ptMin = part == 0 ? 8. : 1.;
    const double ptMax = part == 0 ? 15. : 8.;
    const TString plotParticle = part == 0 ? TString("Hadron (Trigger)") : finalNames[part];
    // part==0 用径迹(Track)，产生层面叫 Trigger；part>0 才用 name[]
    const TString recoName = (part == 0) ? TString("Track") : name[part];
    const TString genName = (part == 0) ? TString("Trigger") : name[part];

    // ---------------- 产生层面 ----------------
    // 坑：不同 production 里 GeneratedWithPV/h* 的类型不一样
    //     （这个文件是 TH3F，之前那个文件是 THnF），原来一律当成 TH2F 强转，
    //     于是 Divide 报 "Histograms have different dimensions"，
    //     接着 genHist->ProjectionX() 在错误类型对象上取到垃圾指针 -> 段错误。
    TObject *genObj = fFile->Get(Form("h-strange-correlation/GeneratedWithPV/h%s", genName.Data()));
    TH2 *genHist = ToEtaPt2D(genObj, Form("GeneratedWithPV/h%s", genName.Data()));
    if (!genHist)
      continue;
    genHist->Sumw2();

    // ---------------- 重建层面 ----------------
    TH3F *recoHist = (TH3F *)fFile->Get(Form("h-strange-correlation/h%sEtaVsPtVsPhi", recoName.Data()));
    if (!recoHist) {
      std::cerr << "[skip] 没有 h" << recoName << "EtaVsPtVsPhi" << std::endl;
      continue;
    }
    Plotter::SetFullRange(recoHist);
    recoHist->Sumw2();
    // 先保留完整 binning 做二维投影，再按 GeV 同时设置 reco/gen 的范围。

    TH3F *recoHist_Bckg = nullptr;
    if (part > 0) {
      recoHist_Bckg = (TH3F *)fFile->Get(Form("h-strange-correlation/h%sEtaVsPtVsPhiBg", recoName.Data()));
      if (recoHist_Bckg) {
        Plotter::SetFullRange(recoHist_Bckg);
        recoHist_Bckg->Sumw2();
      } else {
        std::cerr << "[warn] 没有 h" << recoName << "EtaVsPtVsPhiBg，按无本底处理" << std::endl;
      }
    }
    // (X = pT, Y = eta) 的原始 reco 二维（已减本底）。
    // 注意：Project3D 也是按 "源名字_yx" 复用同名对象的，所以整个流程只做一次；
    // 效率图用 Clone 出来，一维投影也用这个原始二维，避免互相覆盖。
    TH2 *recoRaw = (TH2 *)recoHist->Project3D("yx");
    if (part > 0 && recoHist_Bckg) {
      TH2 *recoRaw_Bckg = (TH2 *)recoHist_Bckg->Project3D("yx");
      if (recoRaw_Bckg)
        recoRaw->Add(recoRaw_Bckg, -1);
    }
    // 触发强子 8--15 GeV/c，关联粒子 1--8 GeV/c。
    recoRaw->GetXaxis()->SetRangeUser(ptMin, ptMax);
    genHist->GetXaxis()->SetRangeUser(ptMin, ptMax);
    recoRaw->GetYaxis()->SetRangeUser(-0.8, 0.8);
    genHist->GetYaxis()->SetRangeUser(-0.8, 0.8);

    if (recoRaw->GetNbinsX() != genHist->GetNbinsX() ||
        recoRaw->GetNbinsY() != genHist->GetNbinsY()) {
      std::cerr << "[skip] " << recoName << " reco/gen 二维 binning 不一致 ("
                << recoRaw->GetNbinsX() << "x" << recoRaw->GetNbinsY() << " vs "
                << genHist->GetNbinsX() << "x" << genHist->GetNbinsY() << ")" << std::endl;
      continue;
    }

    TH2 *recoEtaPtProj = (TH2 *)recoRaw->Clone(Form("hEfficiency%s", name[part].Data()));
    recoEtaPtProj->Divide(genHist);
    TH2 *recoEtaPtProjCloneError = (TH2 *)recoEtaPtProj->Clone("recoEtaPtProjClone");
    for (int i = 1; i <= recoEtaPtProjCloneError->GetNbinsX(); i++) {
      for (int j = 1; j <= recoEtaPtProjCloneError->GetNbinsY(); j++) {
        double error = recoEtaPtProj->GetBinError(i, j);
        recoEtaPtProjCloneError->SetBinContent(i, j, error);
      }
    }
    recoEtaPtProjCloneError->SetName(Form("hEfficiencyUncertainty%s", name[part].Data()));

    TCanvas *can = Plotter::CreateCanvas(Form("canEtaPtEff_%s", name[part].Data()));
    gPad->SetTopMargin(0.12);
    gPad->SetTheta(45);
    gPad->SetPhi(40);
    if (gPad->GetFrame())
      gPad->GetFrame()->SetLineColor(0);
    Plotter::Set2DHistAxes(recoEtaPtProj, "#font[52]{p}_{T} (GeV/#font[52]{c})", "#eta", "#varepsilon", Form("%s: Efficiency vs p_{T} and #eta", plotParticle.Data()));
    recoEtaPtProj->GetXaxis()->SetRangeUser(ptMin, ptMax);
    recoEtaPtProj->GetZaxis()->SetTitleOffset(1);
    recoEtaPtProj->GetXaxis()->SetTitleOffset(1.5);
    recoEtaPtProj->GetYaxis()->SetTitleOffset(1.5);
    recoEtaPtProj->DrawCopy("surf2 fb");
    recoEtaPtProj->DrawCopy("surf same fb");
    recoEtaPtProj->SetName(Form("hEfficiency%s", name[part].Data()));
    can->SaveAs(Form("%s/Effplot_%s_etaPt.png", effDir.Data(), name[part].Data()));

    // ---------------- 一维投影（用未相除的原始二维 recoRaw） ----------------
    // 显式传入积分范围，避免 ProjectionX/Y 的默认参数积分到范围外。
    TH1 *pt_eff = recoRaw->ProjectionX(Form("pt_%s", name[part].Data()), recoRaw->GetYaxis()->GetFirst(), recoRaw->GetYaxis()->GetLast(), "e");
    TH1 *genPtProj = genHist->ProjectionX(Form("genPtProj_%s", name[part].Data()), genHist->GetYaxis()->GetFirst(), genHist->GetYaxis()->GetLast(), "e");
    if (pt_eff && genPtProj)
      pt_eff->Divide(genPtProj);
    TCanvas *canPtEff = Plotter::CreateCanvas(Form("canPtEff_%s", name[part].Data()));
    gPad->SetTopMargin(0.12);
    if (pt_eff) {
      Plotter::SetHistAxes(pt_eff, "#font[52]{p}_{T} (GeV/#font[52]{c})", "#varepsilon");
      Plotter::SetHist(pt_eff, Form("%s: Efficiency vs p_{T}", plotParticle.Data()), 20, kBlack, 1.2);
      pt_eff->GetXaxis()->SetRangeUser(ptMin, ptMax);
      pt_eff->DrawCopy();
    }

    TPaveText *pave = new TPaveText();
    Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.63, 0.88);
    pave->AddText("ALICE, Work in Progress");
    pave->AddText("pp, 5.36 TeV");
    pave->AddText(Form("%s, |#eta| < 0.8", finalNames[part].Data()));
    pave->AddText(Form("%g < #font[52]{p}_{T} < %g GeV/#font[52]{c}", ptMin, ptMax));
    pave->Draw("same");
    canPtEff->SaveAs(Form("%s/Effplot_%s_pt.png", effDir.Data(), name[part].Data()));

    TH1 *eta_eff = recoRaw->ProjectionY(Form("eta_%s", name[part].Data()), recoRaw->GetXaxis()->GetFirst(), recoRaw->GetXaxis()->GetLast(), "e");
    TH1 *genEtaProj = genHist->ProjectionY(Form("genEtaProj_%s", name[part].Data()), genHist->GetXaxis()->GetFirst(), genHist->GetXaxis()->GetLast(), "e");
    if (eta_eff && genEtaProj)
      eta_eff->Divide(genEtaProj);

    TCanvas *canEtaEff = Plotter::CreateCanvas(Form("canEtaEff_%s", name[part].Data()));
    gPad->SetTopMargin(0.12);
    if (eta_eff) {
      Plotter::SetHistAxes(eta_eff, "#eta", "#varepsilon");
      Plotter::SetHist(eta_eff, Form("%s: Efficiency vs #eta", plotParticle.Data()), 20, kBlack, 1.2);
      eta_eff->GetXaxis()->SetRangeUser(-0.8, 0.8);
      eta_eff->DrawCopy("");
    }
    pave->Draw("same");
    canEtaEff->SaveAs(Form("%s/Effplot_%s_eta.png", effDir.Data(), name[part].Data()));

    TFile *fileNew = new TFile(Form("%s/Eff_%s.root", effDir.Data(), name[part].Data()), "RECREATE");
    if (!fileNew || fileNew->IsZombie()) {
      std::cerr << "[ERROR] 无法创建 Eff_" << name[part].Data() << ".root" << std::endl;
      continue;
    }
    if (eta_eff)
      eta_eff->Write();
    if (pt_eff)
      pt_eff->Write();
    recoEtaPtProj->Write();
    recoEtaPtProjCloneError->Write();
    fileNew->Close();
  }
}
