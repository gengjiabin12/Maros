#include "Plotter.h"

void ScaleMixing(TH2F *histMix);
void ProjectToDeltaEtaAndFlattenPhi(TH2F *h2, bool preserveIntegral = true);
void MixingCorrectionNotExpand(TString particle = "Lambda", TString region = "Signal", Int_t mult_i = 0, Int_t itype = 0, bool closuretest = false, TString resultfolder = "25.9") {
  // Define multiplicity bins - now includes "MB" as one option
  int isPPRef = resultfolder.Contains("ppref", TString::kIgnoreCase) ? 0 : 1;
  std::regex re(R"(id(.*))");
  std::smatch match;
  std::string idStr = "";
  std::string ct = "";
  std::string str = resultfolder.Data();
  if (std::regex_search(str, match, re))
    idStr = "_" + match[1];
  if (closuretest)
    ct = "_ct";
  // idStr="_Anits1";
  TString multOrcent[] = {"Multiplicity", "Centrality"};
  TString multBinsName[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult",
                            "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multBinsName1[] = {"MB", "0_5%", "5_10%", "10_20%", "20_30%",
                             "30_40%", "40_50%", "50_70%", "70_100%"};

  TString variationTypes[] = {"Default", "K0Loose", "K0Tight", "MassTight", "MassLoose",
                              "PVAcceptanceTight", "TPCcrossedRowsTriggerTight",
                              "TPCcrossedRowsAssociatedTight", "TriggDCATight",
                              "TPCPIDTight", "TPCPIDLoose"};
  Float_t ptTriggBins[] = {8, 15};
  Float_t ptRanges[] = {1, 8};
  const Int_t nPtBins = 9;
  const Int_t nPtTriggBins = 4;
  TFile *fFile = 0;
  THnF *same = 0;
  THnF *mix = 0;
  TH2F *fHistCorrected[nPtBins][nPtTriggBins];
  TH1F *fHistCorrected1D[nPtBins][nPtTriggBins]; // Used for all cases now
  TH2F *fHistSame[nPtBins][nPtTriggBins];
  TH2F *fHistSameProjection[nPtBins][nPtTriggBins][10];
  TH2F *fHistSameProjectionClone[nPtBins][nPtTriggBins][10];
  TH2F *fHistMix[nPtBins][nPtTriggBins] = {nullptr};
  TH2F *fHistMixProjection[nPtBins][nPtTriggBins][10];
  TH2D *mixCon[nPtBins];
  TH2D *mixConProjection[nPtBins][nPtTriggBins][10];

  bool needExpanded = false;
  fFile = new TFile(Form("../analysisresult/%s/AnalysisResults.root", resultfolder.Data()));
  TFile *fFile2;
  TFile *fFile3;
  fFile3 = new TFile("/home/mima/下载/Macros/analysisresult/758813CPPrefLHC25aq_pass1_medium/AnalysisResults.root");

  THnF *same1;
  if (closuretest) {
    same1 = (THnF *)fFile->Get(Form("h-strange-correlation%s/ClosureTest/sameEvent/%s", idStr.c_str(), particle.Data()));
  } else {
    same1 = (THnF *)fFile->Get(Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
  }
  TH1C *axisoriginal = (TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hMultAxis", idStr.c_str()));
  if (same1->GetAxis(5)->GetNbins() != axisoriginal->GetXaxis()->GetNbins())
    needExpanded = true;

  if (needExpanded && !closuretest) {
    std::cout << "Closure test mode: npdata" << std::endl;
    fFile = new TFile(Form("../analysisresult/%s/AnalysisResults_%s_Expanded.root", resultfolder.Data(), variationTypes[itype].Data()));
    same = (THnF *)fFile->Get(Form("Same_%s_%s_Expanded", particle.Data(), region.Data()));
    mix = (THnF *)fFile->Get(Form("Mixed_%s_%s_Expanded", particle.Data(), region.Data()));
  } else if (closuretest) {
    std::cout << "Closure test mode: mc" << std::endl;
    fFile2 = new TFile(Form("../analysisresult/%s/Convolution_PtTrigger2.root", resultfolder.Data()));
    same = (THnF *)fFile->Get(Form("h-strange-correlation%s/ClosureTest/sameEvent/%s", idStr.c_str(), particle.Data()));
    mix = (THnF *)fFile->Get(Form("h-strange-correlation%s/ClosureTest/mixedEvent/%s", idStr.c_str(), particle.Data()));
  } else {
    std::cout << "Closure test mode: data" << std::endl;
    same = (THnF *)fFile->Get(Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
    mix = (THnF *)fFile->Get(Form("h-strange-correlation%s/mixedEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
  }
  if (!same) {
    std::cerr << "Error: Could not retrieve histogram " << Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()) << std::endl;
    return; // Exit the function if the histogram is not found
  }
  if (!mix) {
    std::cerr << "Error: Could not retrieve histogram " << Form("h-strange-correlation%s/mixedEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()) << std::endl;
    return; // Exit the function if the histogram is not found
  }
  TAxis *axisPtasso = same->GetAxis(2);
  TAxis *axisPtTrig = same->GetAxis(3);
  int ptassonbin[] = {axisPtasso->FindBin(ptRanges[0]), axisPtasso->FindBin(ptRanges[1])};
  int pttrignbin[] = {axisPtTrig->FindBin(ptTriggBins[0]), axisPtTrig->FindBin(ptTriggBins[1])};
  std::cout << "第一个触发粒子bin: " << pttrignbin[0] << ", 第二个触发粒子bin: " << pttrignbin[1] << std::endl;
  std::cout << "第一个关联粒子bin: " << ptassonbin[0] << ", 第二个关联粒子bin: " << ptassonbin[1] << std::endl;
  double binFillThn[6] = {-1.4, 1.55, 1.5, 10, 6, 1}; // double binFillThn[6] = {deltaphi, deltaeta, ptassoc, pttrigger, pvz, mult};
  float con = same->GetBinContent(same->GetBin(binFillThn));
  float error = same->GetBinError(same->GetBin(binFillThn));
  // same->Sumw2();
  // mix->Sumw2();

  std::cout << "内容:" << con << ";" << error << std::endl;

  int nMultBins = same->GetAxis(5)->GetNbins();
  // Only set multiplicity range if not MB (mult_i == 0)
  if (mult_i > 0) {
    same->GetAxis(5)->SetRange(mult_i, mult_i); // Adjusted index since MB is now at 0
    mix->GetAxis(5)->SetRange(mult_i, mult_i);  // Adjusted index since MB is now at 0
  } else {
    same->GetAxis(5)->SetRange(1, nMultBins);
    mix->GetAxis(5)->SetRange(1, nMultBins);
  }

  // same->GetAxis(1)->SetRange(4, 60);
  // mix->GetAxis(1)->SetRange(4, 60);

  Int_t nPVbins = same->GetAxis(4)->GetNbins();
  std::cout << "Number of PV bins: " << nPVbins << std::endl;
  if (itype != 0)
    nPVbins = 3;

  TFile *fFileNew = TFile::Open(Form("../analysisresult/%s/MixCorrected/%s/%s/MixCorrected%s_%s_%s_%s.root",
                                     resultfolder.Data(), particle.Data(), variationTypes[itype].Data(),
                                     ct.c_str(), region.Data(), particle.Data(), multBinsName[mult_i].Data()),
                                "RECREATE");

  for (Int_t iPtTrigg = pttrignbin[0]; iPtTrigg < pttrignbin[1]; iPtTrigg++) {
    same->GetAxis(3)->SetRange(iPtTrigg, iPtTrigg); // axisPtTriggerNDim
    mix->GetAxis(3)->SetRange(iPtTrigg, iPtTrigg);

    TCanvas *c1 = new TCanvas("c1", "c1", 5000, 3500);
    c1->Divide(3, 3);

    for (Int_t iPt = ptassonbin[0]; iPt < ptassonbin[1]; iPt++) {
      // same->GetAxis(4)->SetRange(1, nPVbins); // axisVtxZNDim
      // mix->GetAxis(4)->SetRange(1, nPVbins);

      same->GetAxis(2)->SetRange(iPt, iPt); // axisPtAssocNDim
      mix->GetAxis(2)->SetRange(iPt, iPt);
      TH1::AddDirectory(kFALSE);
      fHistSame[iPt][iPtTrigg] = (TH2F *)same->Projection(0, 1);
      fHistSame[iPt][iPtTrigg]->SetName(Form("fHistSame_%s_pt%d_ptTrigg%d", particle.Data(), iPt, iPtTrigg));
      fHistSame[iPt][iPtTrigg]->Scale(1. / fHistSame[iPt][iPtTrigg]->GetXaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Scale(1. / fHistSame[iPt][iPtTrigg]->GetYaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Write();
      fHistSame[iPt][iPtTrigg]->Delete();

      fHistMix[iPt][iPtTrigg] = (TH2F *)mix->Projection(0, 1);
      fHistMix[iPt][iPtTrigg]->SetName(Form("fHistMixed_%s_pt%d_ptTrigg%d", particle.Data(), iPt, iPtTrigg));
      ScaleMixing(fHistMix[iPt][iPtTrigg]);
      fHistMix[iPt][iPtTrigg]->Write();

      // For MB case (mult_i == 0), we only use the first PV bin (iPvz=0)
      // For other cases, we use all PV bins
      Int_t pvStart = 0;
      Int_t pvEnd = nPVbins - 1;

      for (Int_t iPvz = pvStart; iPvz <= pvEnd; iPvz++) {

        same->GetAxis(4)->SetRange(iPvz + 1, iPvz + 1);
        mix->GetAxis(4)->SetRange(iPvz + 1, iPvz + 1);

        fHistSameProjection[iPt][iPtTrigg][iPvz] = (TH2F *)same->Projection(0, 1);
        fHistSameProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistSameNotC_%s_pt%d%d_ptTrigg%d",
                                                               particle.Data(), iPvz, iPt, iPtTrigg));
        fHistSameProjection[iPt][iPtTrigg][iPvz]->Write();
        fHistSameProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistSame_%s_pt%d%d_ptTrigg%d",
                                                               particle.Data(), iPvz, iPt, iPtTrigg));
        fHistSameProjectionClone[iPt][iPtTrigg][iPvz] = (TH2F *)same->Projection(0, 1);

        fHistMixProjection[iPt][iPtTrigg][iPvz] = (TH2F *)mix->Projection(0, 1);
        fHistMixProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistMix_%s_pt%d%d_ptTrigg%d",
                                                              particle.Data(), iPvz, iPt, iPtTrigg));
        // if (closuretest)
        ProjectToDeltaEtaAndFlattenPhi(fHistMixProjection[iPt][iPtTrigg][iPvz], true);
        ScaleMixing(fHistMixProjection[iPt][iPtTrigg][iPvz]);
        fHistMixProjection[iPt][iPtTrigg][iPvz]->Write();
        fHistSameProjection[iPt][iPtTrigg][iPvz]->Divide(fHistMixProjection[iPt][iPtTrigg][iPvz]);

        fHistSameProjection[iPt][iPtTrigg][iPvz]->Write();

        if (iPvz == 0) {
          fHistCorrected[iPt][iPtTrigg] = (TH2F *)fHistSameProjection[iPt][iPtTrigg][iPvz]->Clone();
          fHistCorrected[iPt][iPtTrigg]->SetName(Form("fHistCorrected_%s_pt%d_ptTrigg%d",
                                                      particle.Data(), iPt, iPtTrigg));
        } else {
          fHistCorrected[iPt][iPtTrigg]->Add(fHistSameProjection[iPt][iPtTrigg][iPvz]);
        }
      }
      // Set histogram properties
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitle("#Delta#eta");
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitle("#Delta#varphi");
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitle("#frac{d^{2}N}{d#Delta#eta d#Delta#varphi}");
      fHistCorrected[iPt][iPtTrigg]->SetTitle(Form("h-%s Cent %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", particle.Data(), multBinsName1[mult_i].Data(),
                                                   axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitleOffset(1.);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitleOffset(1.);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitleOffset(1.5);
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->SetStats(kFALSE);
      TCanvas *csumvtx = new TCanvas("csumvtx", "csumvtx", 1000, 800);
      fHistCorrected[iPt][iPtTrigg]->DrawCopy("surf1");
      csumvtx->SaveAs(Form("../analysisresult/%s/Plots/%s2D/%s/2D%s_AssoPtbin%i_%s_%s_ptTrigg%g_%g_%s.png", resultfolder.Data(), particle.Data(), region.Data(), ct.c_str(), iPt, particle.Data(), region.Data(),
                           axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), multBinsName[mult_i].Data()));
      delete csumvtx;
      fHistCorrected[iPt][iPtTrigg]->Write();

      // Create and write 1D projections for all cases
      fHistCorrected1D[iPt][iPtTrigg] = (TH1F *)fHistCorrected[iPt][iPtTrigg]->ProjectionY();
      fHistCorrected1D[iPt][iPtTrigg]->Write(Form("fHistCorrected1D_%s_pt%d_ptTrigg%d",
                                                  particle.Data(), iPt, iPtTrigg));
      int newipt = iPt - ptassonbin[0] + 1;
      if (iPt == 4) {
        c1->Clear();
        c1->Divide(3, 3);
      }
      int npt = newipt < 4 ? newipt : newipt - 3;

      c1->cd(npt + 3);
      // 下面是画mixevent的图
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
      pave->AddText(Form("%g < #font[12]{p}^{trigg}_{T} < %g GeV/#font[12]{c}", axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg)));
      pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      pave->AddText("0 < VtxZ < 2 cm");
      fHistMixProjection[iPt][iPtTrigg][5]->GetZaxis()->SetMaxDigits(2);
      fHistMixProjection[iPt][iPtTrigg][5]->SetTitle(Form("MixEvent %s %s", multOrcent[isPPRef].Data(), multBinsName1[mult_i].Data()));
      fHistMixProjection[iPt][iPtTrigg][5]->SetStats(0);
      fHistMixProjection[iPt][iPtTrigg][5]->DrawCopy("surf2");
      fHistMixProjection[iPt][iPtTrigg][5]->DrawCopy("surf same");
      pave->Draw("same");
      c1->cd(npt);
      // 下面是画sameevent校正前的图
      fHistSameProjectionClone[iPt][iPtTrigg][5]->GetZaxis()->SetMaxDigits(2);
      fHistSameProjectionClone[iPt][iPtTrigg][5]->SetTitle(Form("SameEvent %s %s", multOrcent[isPPRef].Data(), multBinsName1[mult_i].Data()));
      fHistSameProjectionClone[iPt][iPtTrigg][5]->SetStats(0);
      fHistSameProjectionClone[iPt][iPtTrigg][5]->DrawCopy("surf2");
      fHistSameProjectionClone[iPt][iPtTrigg][5]->DrawCopy("surf same");
      pave->Draw("same");
      // 下面是画sameevent校正后的图
      c1->cd(npt + 6);
      fHistSameProjection[iPt][iPtTrigg][5]->GetZaxis()->SetMaxDigits(2);
      fHistSameProjection[iPt][iPtTrigg][5]->SetTitle(Form("Corrected %s %s", multOrcent[isPPRef].Data(), multBinsName1[mult_i].Data()));
      fHistSameProjection[iPt][iPtTrigg][5]->SetStats(0);
      fHistSameProjection[iPt][iPtTrigg][5]->DrawCopy("surf2");
      fHistSameProjection[iPt][iPtTrigg][5]->DrawCopy("surf same");
      pave->Draw("same");
      if (iPt == 3 || iPt == 5)
        c1->SaveAs(Form("../analysisresult/%s/Plots/%s2D/%s/2D%s_AssoPt1_8_%s_%s_ptTrigg%g_%g_%s_%i.png", resultfolder.Data(), particle.Data(), region.Data(), ct.c_str(), particle.Data(), region.Data(),
                        axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), multBinsName[mult_i].Data(), iPt));
    }

    delete c1;
    TCanvas *c2 = new TCanvas("c2", "c2", 6000, 3000);
    c2->Divide(4, 2);
    for (Int_t iPt = ptassonbin[0]; iPt < ptassonbin[1] - 1; iPt++) {

      c2->cd(iPt - ptassonbin[0] + 1);
      if (!fHistMix[iPt][iPtTrigg]) {
        std::cout << "错了" << std::endl;
      }
      TH2F *fHistMixClone = static_cast<TH2F *>(fHistMix[iPt][iPtTrigg]->Clone());
      // 这是一维的
      TH1D *fHistMix1D1 = fHistMix[iPt][iPtTrigg]->ProjectionX();
      TH1D *fHistMix1D2 = fHistMix[iPt + 1][iPtTrigg]->ProjectionX();
      fHistMix1D1->Add(fHistMix1D2, -1);
      fHistMix1D1->Divide(fHistMix1D2);
      fHistMix1D1->SetTitle(Form("MixEvent %s %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", multOrcent[isPPRef].Data(), multBinsName1[mult_i].Data(),
                                 axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      fHistMix1D1->Draw();
      // 这是二维的
      fHistMixClone->Add(fHistMix[iPt + 1][iPtTrigg], -1);
      fHistMixClone->Divide(fHistMix[iPt + 1][iPtTrigg]);
      c2->cd(iPt - ptassonbin[0] + 5);
      fHistMixClone->SetTitle(Form("MixEvent %s %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", multOrcent[isPPRef].Data(), multBinsName1[mult_i].Data(),
                                   axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));

      fHistMixClone->Draw("surf1");
      c2->SaveAs(Form("../analysisresult/%s/Plots/%s2D/%s/ratio%s_AssoPt1_8_%s_%s_ptTrigg%g_%g_%s.png", resultfolder.Data(), particle.Data(), region.Data(), ct.c_str(), particle.Data(), region.Data(),
                      axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), multBinsName[mult_i].Data()));
    }
    delete c2;
    fFileNew->Close();
  }
}
//____________________________________________________________________
void ScaleMixing(TH2F *histMix) {
  Int_t nPhiBins = histMix->GetYaxis()->GetNbins();
  Int_t bin0 = histMix->GetXaxis()->FindBin(0.);
  Int_t bin1 = histMix->GetXaxis()->FindBin(-0.000001);
  Double_t scale = 0.;

  for (Int_t iBinPhi = 1; iBinPhi <= nPhiBins; iBinPhi++) {
    scale += histMix->GetBinContent(bin0, iBinPhi + 1);
    scale += histMix->GetBinContent(bin1, iBinPhi + 1);
  }
  scale = scale / (2 * nPhiBins);

  if (scale != 0)
    histMix->Scale(1. / scale);
  cout << "scale     " << scale << endl;
};

void ProjectToDeltaEtaAndFlattenPhi(TH2F *h2, bool preserveIntegral) {
  if (!h2) {
    std::cerr << "[ProjectToDeltaEtaAndFlattenPhi] 输入直方图为空" << std::endl;
    return;
  }
  const int nBinsX = h2->GetNbinsX(); // Δη
  const int nBinsY = h2->GetNbinsY(); // Δφ

  // 1) 投影到 Δη：对 Δφ 求和（临时对象，用完删掉）
  TH1D *projEta = h2->ProjectionX(Form("%s_etaProj", h2->GetName()));

  // 2) 每个 Δφ bin 都用同一条 Δη 分布覆盖
  const double norm = preserveIntegral ? (double)nBinsY : 1.0;
  for (int iY = 1; iY <= nBinsY; ++iY) {
    for (int iX = 1; iX <= nBinsX; ++iX) {
      h2->SetBinContent(iX, iY, projEta->GetBinContent(iX) / norm);
      h2->SetBinError(iX, iY, projEta->GetBinError(iX) / norm);
    }
  }
  h2->SetEntries(h2->GetSumOfWeights());

  delete projEta;
}