#include "Plotter.h"
Double_t mean = 0.0;
Double_t sigma = 1.0;
Double_t BackgroundFunc1(const Double_t *x, const Double_t *par)
{
  Double_t xVal = x[0];

  if (xVal > par[10] && xVal < par[11])
  {
    TF1::RejectPoint();
    return 0;
  }
  return par[7] + par[8] * xVal;
}
// 1. 水晶球函数（信号部分，与之前一致）
// 参数：par[0]=振幅, par[1]=均值μ, par[2]=宽度σ, par[3]=左侧n, (mu-par[4])/sigma=左侧α, par[5]=右侧n, (mu+par[6])/sigma=右侧α
Double_t CrystalBall(Double_t *x, Double_t *par)
{
  Double_t mu = par[1];             // 峰位置（mean）
  Double_t sigma = par[2];          // 峰宽度（sigma）
  Double_t six_sigma = 6.0 * sigma; // 6σ边界

  // 左侧拖尾：x < 左侧拖尾起始位置
  if (x[0] < par[4])
  {
    Double_t d = (par[4] - mu) / sigma;
    Double_t a = TMath::Power(par[3] / d, -par[3]) * TMath::Exp(-d * d / 2.0);
    Double_t b = par[3] / d + d;
    return par[0] * a * TMath::Power(b - (x[0] - mu) / sigma, par[3]);
  }
  // 右侧拖尾：x > 右侧拖尾起始位置
  else if (x[0] > par[6])
  {
    Double_t c = (par[6] - mu) / sigma;
    Double_t a = TMath::Power(-par[5] / c, -par[5]) * TMath::Exp(-c * c / 2.0);
    Double_t b = -par[5] / c - c;
    return par[0] * a * TMath::Power(b + (x[0] - mu) / sigma, par[5]);
  }
  // 中间高斯部分：左侧拖尾起始 ≤ x ≤ 右侧拖尾起始
  else
  {
    Double_t delta = (x[0] - mu) / sigma;
    return par[0] * TMath::Exp(-delta * delta / 2.);
  }
}

Double_t CrystalBallPlusQuadratic(Double_t *x, Double_t *par)
{
  Double_t crystalBallValue = CrystalBall(x, par);                               // 水晶球函数
  Double_t BackgroundFunc1Value = par[7] + par[8] * x[0] + par[9] * x[0] * x[0]; // 二次函数
  return crystalBallValue + BackgroundFunc1Value;
}

void MixingCorrectionMass(TString particle = "Lambda", TString region = "Signal", Int_t mult_i = 1, Int_t itype = 0, TString resultfolder = "708162pbpb25anpass1mass")
{
  // Define multiplicity bins - now includes "MB" as one option
  int isPPRef = resultfolder.Contains("ppref", TString::kIgnoreCase) ? 0 : 1;
  std::regex re(R"(id(.*))");
  std::smatch match;
  std::string idStr = "";
  std::string str = resultfolder.Data();
  if (std::regex_search(str, match, re))
    idStr = "_" + match[1];
  std::cout << "ID String: " << idStr << std::endl;
  TString multOrcent[] = {"Multiplicity", "Centrality"};
  TString multBinsName[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult",
                            "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multBinsName1[] = {"MB", "0_5%", "5_10%", "10_20%", "20_30%",
                             "30_40%", "40_50%", "50_70%", "70_100%"};
  TString variationTypes[] = {"Default", "K0Loose", "K0Tight", "MassTight", "MassLoose",
                              "PVAcceptanceTight", "TPCcrossedRowsTriggerTight",
                              "TPCcrossedRowsAssociatedTight", "TriggDCATight",
                              "TPCPIDTight", "TPCPIDLoose"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString histinput[7] = {"h3dMassK0Short", "h3dMassLambda", "h3dMassAntiLambda", "h3dMassXiMinus", "h3dMassXiPlus", "h3dMassOmegaMinus", "h3dMassOmegaPlus"};
  TString particleName[] = {"K0s", "Lambda", "AntiLambda", "Xi", "Omega"};
  float rlEdge[2][2][3][2] = {{{{0.45, 0.54}, {1.1, 1.13}, {1.1, 1.13}}, {{0.042, 0.042}, {0.020, 0.025}, {0.02, 0.02}}},     // pbpb
                              {{{0.462, 0.53}, {1.1, 1.13}, {1.1, 1.13}}, {{0.042, 0.042}, {0.020, 0.025}, {0.005, 0.005}}}}; // pp
  float rlgaus[3][2] = {{0.48, 0.51}, {1.1114, 1.11987}, {1.1114, 1.11987}};
  Float_t ptTriggBins[] = {8, 15};
  Float_t ptRanges[] = {1, 8};
  int i = particle == "K0Short" ? 0 : 1;

  TFile *fFile = 0;
  THnF *same = 0;
  THnF *mix = 0;
  bool needExpanded = false;
  fFile = new TFile(Form("../analysisresult/%s/AnalysisResults.root", resultfolder.Data()));
  THnF *same1 = (THnF *)fFile->Get(Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
  TH1C *axes[2] = {(TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hPtAssocAxis", idStr.c_str())),
                   (TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hPtTriggerAxis", idStr.c_str()))};
  TAxis *axisPtasso = axes[0]->GetXaxis();
  TAxis *axisPtTrig = axes[1]->GetXaxis();

  TH1C *axisoriginal = (TH1C *)fFile->Get(Form("h-strange-correlation%s/axes/hMultAxis", idStr.c_str()));
  TH2F *histTriggers = (TH2F *)fFile->Get(Form("h-strange-correlation%s/sameEvent/TriggerParticlesV0", idStr.c_str()));
  if (same1->GetAxis(5)->GetNbins() != axisoriginal->GetXaxis()->GetNbins())
    needExpanded = true;

  if (needExpanded)
  {
    fFile = new TFile(Form("../analysisresult/%s/AnalysisResults_%s_Expanded.root", resultfolder.Data(), variationTypes[itype].Data()));
    same = (THnF *)fFile->Get(Form("Same_%s_%s_Expanded", particle.Data(), region.Data()));
    mix = (THnF *)fFile->Get(Form("Mixed_%s_%s_Expanded", particle.Data(), region.Data()));
  }
  else
  {
    same = (THnF *)fFile->Get(Form("h-strange-correlation%s/sameEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
    mix = (THnF *)fFile->Get(Form("h-strange-correlation%s/mixedEvent/%s/%s", idStr.c_str(), region.Data(), particle.Data()));
  }
  int ptassonbin[] = {axisPtasso->FindBin(ptRanges[0]), axisPtasso->FindBin(ptRanges[1])};
  int pttrignbin[] = {axisPtTrig->FindBin(ptTriggBins[0]), axisPtTrig->FindBin(ptTriggBins[1])};
  std::cout << "第一个触发粒子bin: " << pttrignbin[0] << ", 第二个触发粒子bin: " << pttrignbin[1] << std::endl;
  std::cout << "第一个关联粒子bin: " << ptassonbin[0] << ", 第二个关联粒子bin: " << ptassonbin[1] << std::endl;

  if (mult_i > 0)
  {
    same->GetAxis(5)->SetRange(mult_i, mult_i); // Adjusted index since MB is now at 0
    histTriggers->GetYaxis()->SetRange(mult_i, mult_i);
  }
  else
  {
    same->GetAxis(5)->SetRange(1, same->GetAxis(5)->GetNbins());
    histTriggers->GetYaxis()->SetRange(1, histTriggers->GetYaxis()->GetNbins());
  }
  TH1F *hist1DTriggers = (TH1F *)histTriggers->ProjectionX();

  // same->GetAxis(1)->SetRange(4, 60);

  const Int_t nPtBins = 9;
  const Int_t nPtTriggBins = 4;
  const Int_t nphi = 36;
  TH1F *fHistSame[nPtBins + 1][nPtTriggBins][nphi + 1];
  float yields[nPtBins + 1][nPtTriggBins][nphi + 1];
  float yields_err[nPtBins + 1][nPtTriggBins][nphi + 1];

  Int_t nPVbins = same->GetAxis(4)->GetNbins();
  same->GetAxis(4)->SetRange(1, nPVbins); // axisVtxZNDim
  std::cout << "Number of PV bins: " << nPVbins << std::endl;
  if (itype != 0)
    nPVbins = 3;

  TFile *fFileNew = TFile::Open(Form("../analysisresult/%s/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",
                                     resultfolder.Data(), particle.Data(), variationTypes[itype].Data(), region.Data(),
                                     particle.Data(), multBinsName[mult_i].Data()),
                                "RECREATE");
  Double_t nTriggErr;
  Float_t nTrigg = hist1DTriggers->IntegralAndError(histTriggers->GetXaxis()->FindBin(ptTriggBins[0]), histTriggers->GetXaxis()->FindBin(ptTriggBins[1]) - 1e-5f, nTriggErr);

  for (Int_t iPtTrigg = pttrignbin[0]; iPtTrigg < pttrignbin[1]; iPtTrigg++)
  {
    TCanvas *c2 = new TCanvas("c2", "c2", 4800, 3600);
    c2->Divide(4, 4);
    same->GetAxis(3)->SetRange(iPtTrigg, iPtTrigg);
    for (Int_t iPt = ptassonbin[0]; iPt < ptassonbin[1]; iPt++)
    {
      TCanvas *c1 = new TCanvas("c1", "c1", 10000, 7000);
      c1->Divide(2, 2);
      same->GetAxis(2)->SetRange(iPt, iPt); // axisPtAssocNDim
      TH1F *fHistSamedeltaphi = (TH1F *)same1->Projection(0);
      for (int phi = 1; phi <= same->GetAxis(0)->GetNbins(); phi++)
      {
        std::cout << "Processing: Particle = " << particle.Data() << ", Region = " << region.Data()
                  << ", MultClass = " << multBinsName[mult_i].Data() << ", PtAssocBin = " << iPt
                  << ", PtTriggBin = " << iPtTrigg << ", PhiBin = " << phi << std::endl;
        same->GetAxis(0)->SetRange(phi, phi);
        TH1::AddDirectory(kFALSE);
        fHistSame[iPt][iPtTrigg][phi] = (TH1F *)same->Projection(1);
        fHistSame[iPt][iPtTrigg][phi]->SetName(Form("fHistSame_%s_pt%d_ptTrigg%d_phi%d", particle.Data(), iPt, iPtTrigg, phi));
        fHistSame[iPt][iPtTrigg][phi]->GetYaxis()->SetTitle("Counts");

        float r = rlEdge[isPPRef][0][i][0];
        float l = rlEdge[isPPRef][0][i][1];
        fHistSame[iPt][iPtTrigg][phi]->GetXaxis()->SetRangeUser(r, l);
        double ymin = fHistSame[iPt][iPtTrigg][phi]->GetXaxis()->GetXmin();
        double ymax = fHistSame[iPt][iPtTrigg][phi]->GetXaxis()->GetXmax();
        fHistSame[iPt][iPtTrigg][phi]->SetStats(0);
        fHistSame[iPt][iPtTrigg][phi]->SetMarkerStyle(20);
        fHistSame[iPt][iPtTrigg][phi]->SetLineWidth(1);

        double h = fHistSame[iPt][iPtTrigg][phi]->GetMaximum() - fHistSame[iPt][iPtTrigg][phi]->GetMinimum();
        double shift = 0;
        TF1 *combinedFit = new TF1("combinedFit", CrystalBallPlusQuadratic, ymin, ymax, 11);
        TF1 *cb = new TF1("cb", "CrystalBall", ymin - shift, ymax + shift, 7);
        TF1 *bg = new TF1("bg", "BackgroundFunc1", ymin - shift, ymax + shift, 12);
        TF1 *bg2 = new TF1("bg2", "[0]+[1]*x+[2]*x*x", ymin - shift, ymax + shift);
        TF1 *gaus = new TF1("gaus", "[0]+[3]*TMath::Gaus(x,[4],[5])", rlgaus[i][0], rlgaus[i][1]);
        gaus->SetParameter(3, h);
        gaus->SetParLimits(4, rlEdge[isPPRef][0][i][0], rlEdge[isPPRef][0][i][1]);
        gaus->SetParLimits(5, 0.0, 0.06);
        fHistSame[iPt][iPtTrigg][phi]->Fit("gaus", "N", "", rlgaus[i][0], rlgaus[i][1]);
        gaus->SetLineColor(kGreen);
        // gaus->Draw("same");

        double mg = gaus->GetParameter(4);
        double sgm = gaus->GetParameter(5);
        double left = mg - (7.) * sgm;
        double right = mg + (7.) * sgm;
        if (phi == 36)
          std::cout << "left: " << left << ", right: " << right << std::endl;
        bg->FixParameter(10, left);
        bg->FixParameter(11, right);
        bg->SetRange(ymin, ymax);
        TFitResultPtr fitbgresult = fHistSame[iPt][iPtTrigg][phi]->Fit("bg", "nmsrw", "", ymin - shift, ymax + shift);
        bg2->SetLineColor(kBlue);
        bg2->SetParameter(0, bg->GetParameter(7));
        bg2->SetParameter(1, bg->GetParameter(8));
        bg2->SetParameter(2, bg->GetParameter(9));
        bg2->SetLineWidth(3);

        combinedFit->SetParameter(0, gaus->GetParameter(3));
        combinedFit->SetParameter(1, mg);
        combinedFit->SetParameter(2, gaus->GetParameter(5));
        combinedFit->SetParameter(3, -50);
        combinedFit->SetParameter(5, -50);
        combinedFit->SetParLimits(0, 0.9 * h, 1.2 * h);
        combinedFit->SetParLimits(1, mg - 0.5 * sgm, mg + 0.5 * sgm);
        combinedFit->SetParLimits(2, 0.7 * sgm, 1.3 * sgm);
        combinedFit->SetParLimits(3, -10, 0);
        combinedFit->SetParLimits(4, mg - 4 * sgm, mg - 0.1 * sgm);
        combinedFit->SetParLimits(5, -10, 0);
        combinedFit->SetParLimits(6, mg + 0.1 * sgm, mg + 4 * sgm);
        combinedFit->FixParameter(7, bg->GetParameter(7));
        combinedFit->FixParameter(8, bg->GetParameter(8));
        combinedFit->FixParameter(9, bg->GetParameter(9));
        combinedFit->SetNpx(1000);
        combinedFit->SetLineWidth(3);
        TFitResultPtr fitresult = fHistSame[iPt][iPtTrigg][phi]->Fit("combinedFit", "MESN", "", ymin, ymax);
        TMatrixDSym covSignal(7);
        for (int i = 0; i < 7; i++)
        {
          cb->SetParameter(i, combinedFit->GetParameter(i));
          for (int j = 0; j < 7; j++)
          {
            covSignal(i, j) =
                fitresult->GetCovarianceMatrix()(i, j);
          }
        }
        TLine *line = new TLine(left, 0, left, h);
        TLine *line2 = new TLine(right, 0, right, h);
        line->SetLineColor(kRed);
        line->SetLineWidth(2);
        line2->SetLineColor(kRed);
        line2->SetLineWidth(2);

        if (phi <= 4)
        {
          c1->cd(phi);

          fHistSame[iPt][iPtTrigg][phi]->Draw("PE");
          combinedFit->Draw("same");
          TPaveText *pave = new TPaveText();
          Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
          Double_t chi2 = fitresult->Chi2() / combinedFit->GetNDF();
          if (phi == 1)
          {
            pave->AddText(Form("h-%s", finalNames[i].Data()));
            pave->AddText(Form("%g < #font[12]{p}^{trigg}_{T} < %g GeV/#font[12]{c}", axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg)));
            pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
          }
          pave->AddText(Form("#chi^{2}/NDF=%f", chi2));
          pave->Draw("same");
          bg2->Draw("same");
          line->Draw("same");
          line2->Draw("same");
        }
        // fHistSame[iPt][iPtTrigg][phi]->Write();
        yields[iPt][iPtTrigg][phi] = cb->Integral(ymin, ymax);
        float integralError[2] = {0.0, 0.0};
        integralError[0] = combinedFit->IntegralError(ymin, ymax, fitresult->GetParams(), fitresult->GetCovarianceMatrix().GetMatrixArray(), 0.01);
        integralError[1] = bg->IntegralError(ymin, ymax, fitbgresult->GetParams(), fitbgresult->GetCovarianceMatrix().GetMatrixArray(), 0.01);
        yields_err[iPt][iPtTrigg][phi] = TMath::Sqrt(integralError[0] * integralError[0] + integralError[1] * integralError[1]);
        std::cout << "Integral: " << yields[iPt][iPtTrigg][phi] << "error:" << yields_err[iPt][iPtTrigg][phi] << std::endl;
        // if (phi == 6)
        //   return;
        fHistSamedeltaphi->SetBinContent(phi, yields[iPt][iPtTrigg][phi]);
        fHistSamedeltaphi->SetBinError(phi, yields_err[iPt][iPtTrigg][phi]);
      }
      c1->SaveAs(Form("../analysisresult/%s/Plots/Fits/%s/pairmass_%s_pt%d_ptTrigg%d_mult%s.png",
                      resultfolder.Data(), histinput[i].Data(), particle.Data(),
                      iPt, iPtTrigg, multBinsName[mult_i].Data()));
      c1->Write();
      c1->Delete();
      c2->cd(iPt - ptassonbin[0] + 1);
      fHistSamedeltaphi->SetTitle(Form("cnetrality %s,%g < p_{T}^{trigg} < %g GeV/#font[12]{c}, %g < p_{T}^{assoc} < %g GeV/#font[12]{c}", multBinsName[mult_i].Data(),
                                       axisPtTrig->GetBinLowEdge(iPtTrigg), axisPtTrig->GetBinUpEdge(iPtTrigg), axisPtasso->GetBinLowEdge(iPt), axisPtasso->GetBinUpEdge(iPt)));
      // fHistSamedeltaphi->GetYaxis()->SetRangeUser(0.9 * fHistSamedeltaphi->GetMinimum(), fHistSamedeltaphi->GetMaximum() * 1.1);
      fHistSamedeltaphi->Scale(1.0 / fHistSamedeltaphi->GetBinWidth(1) / fHistSame[1][1][1]->GetBinWidth(1) / nTrigg);
      fHistSamedeltaphi->SetMarkerStyle(20);
      fHistSamedeltaphi->Draw("PE");
      fHistSamedeltaphi->SetName(Form("fHistSamedeltaphi_%s_pt%d_ptTrigg%d", particle.Data(), iPt, iPtTrigg));
      fHistSamedeltaphi->Write();
      c2->SaveAs(Form("../analysisresult/%s/Plots/Fits/%s/pairmass_ptTrigg%d_mult%s.png",
                      resultfolder.Data(), particleName[i].Data(),
                      iPtTrigg, multBinsName[mult_i].Data()));
      // return;
    }
  }
  fFileNew->Close();
}
