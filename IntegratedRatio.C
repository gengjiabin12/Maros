#include "Plotter.h"
#include "TFile.h"
#include "ErrRatioCorr.C"

void IntegratedRatio(Int_t iPart = 0)
{
  
  TString particleName[] = {"K0s", "Lam", "Xi", "Omega", "Pion"};
  Float_t particleMass[] = {0.497, 1.115, 1.321, 1.672, 0.1396};
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  // TString multiplicityNames[]={"0_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_60Mult","60_70Mult","70_80Mult","80_90Mult","90_100Mult"};
  // TString multiplicityPave[]={"0-10%","10-20%","20-30%","30-40%","40-50%","50-60%","60-70%","70-80%","80-90%","90-100%"};
  TString multiplicityNames[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-1%", "1-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString namesRegions[3] = {"fHistNear", "fHistAway", "fHistUE"};
  TString paveRegions[3] = {"Near-side", "Away-side", "Underlying event"};
  TString regions[3] = {"Near", "Away", "UE"};
  TString PhiRegions[3] = {"|#Delta#varphi| < #pi/2", "#pi/2 < |#Delta#varphi| < 3/2#pi", "-#pi/2 < |#Delta#varphi| < 3/2#pi"};
  Color_t colRegions[3][4] = {{kRed - 4, kRed + 1, kRed + 2, kRed - 3}, {kAzure + 7, kBlue, kBlue + 1, kAzure + 3}, {kGreen + 1, kGreen + 2, kGreen + 3, kGreen + 4}};
  int colors[10] = {
    kBlack, kRed+1, kBlue+1, kGreen+2, kOrange+1,
    kViolet+1, kCyan+1, kMagenta+1, kGray+1, kAzure+2
};
  int styles[10] = {20, 21, 22, 23, 24, 25, 26, 27, 28, 29};
  Int_t markers[4] = {20, 21, 29, 33};
  Double_t ptTriggBins[] = {2., 4., 6., 10., 50};
  // Double_t ptTriggBins[] = {0., 1., 2., 3., 100};

  if (iPart > 4)
  {
    cout << "Error!!! Assoc particle not defined !!!" << endl;
    return;
  }

int nRegions = 3;
int nPtTriggBins = 3;
  // PLOT: yields vs multiplicity
  TFile *fileYieldRaw[nPtTriggBins][9];
  TFile *fileYieldLam[nPtTriggBins][9];

  TH1F *histYieldNear[nPtTriggBins][9];
  TH1F *histYieldAway[nPtTriggBins][9];
  TH1F *histYieldUE[nPtTriggBins][9];

  TH1F *histYieldNearLam[nPtTriggBins][9];
  TH1F *histYieldAwayLam[nPtTriggBins][9];
  TH1F *histYieldUELam[nPtTriggBins][9];

  Double_t yield_UE[nPtTriggBins][9];
  Double_t yield_UE_error[nPtTriggBins][9];
  Double_t yield_Near[nPtTriggBins][9];
  Double_t yield_Near_error[nPtTriggBins][9];
  Double_t yield_Away[nPtTriggBins][9];
  Double_t yield_Away_error[nPtTriggBins][9];

  Double_t yield_UELam[nPtTriggBins][9];
  Double_t yield_UE_errorLam[nPtTriggBins][9];
  Double_t yield_NearLam[nPtTriggBins][9];
  Double_t yield_Near_errorLam[nPtTriggBins][9];
  Double_t yield_AwayLam[nPtTriggBins][9];
  Double_t yield_Away_errorLam[nPtTriggBins][9];

  //TString histoName[nRegions] = {"histYieldNearToMB", "histYieldAwayToMB", "histYieldUEToMB"};
/*
  for (Int_t iPtTrigg = 0; iPtTrigg < 1; iPtTrigg++){
    for(Int_t iMult = 0; iMult < 9; iMult++){
      TString stringinrootraw =  Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart].Data(),variationTypes[0].Data(), particleName[iPart].Data(), multiplicityNames[iMult].Data(), iPtTrigg);
      fileYieldRaw[iPtTrigg][iMult] = new TFile(stringinrootraw, "");
      histYieldNear[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistNear");
      histYieldAway[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistAway");
      histYieldUE[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistUE");
      yield_UE[iPtTrigg][iMult]=histYieldUE[iPtTrigg][iMult]->IntegralAndError(histYieldUE[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldUE[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_UE_error[iPtTrigg][iMult],"width");
      yield_Near[iPtTrigg][iMult]=histYieldNear[iPtTrigg][iMult]->IntegralAndError(histYieldNear[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldNear[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_Near_error[iPtTrigg][iMult],"width");
      yield_Away[iPtTrigg][iMult]=histYieldAway[iPtTrigg][iMult]->IntegralAndError(histYieldAway[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldAway[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_Away_error[iPtTrigg][iMult],"width");
      //cout<<yield_Near[iPtTrigg][iMult]<<"  "<<yield_Near_error[iPtTrigg][iMult]<<endl;

      TString stringinrootLam =  Form("../data/Yields/%s/%s_23WithoutFeedDown/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart+1].Data(),variationTypes[0].Data(), particleName[iPart+1].Data(), multiplicityNames[iMult].Data(), iPtTrigg);
      fileYieldLam[iPtTrigg][iMult] = new TFile(stringinrootLam, "");
      histYieldNearLam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistNear");
      histYieldAwayLam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistAway");
      histYieldUELam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistUE");
      yield_UELam[iPtTrigg][iMult]=histYieldUELam[iPtTrigg][iMult]->IntegralAndError(histYieldUELam[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldUELam[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_UE_errorLam[iPtTrigg][iMult],"width");
      yield_NearLam[iPtTrigg][iMult]=histYieldNearLam[iPtTrigg][iMult]->IntegralAndError(histYieldNearLam[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldNearLam[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_Near_errorLam[iPtTrigg][iMult],"width");
      yield_AwayLam[iPtTrigg][iMult]=histYieldAwayLam[iPtTrigg][iMult]->IntegralAndError(histYieldAwayLam[iPtTrigg][iMult]->GetXaxis()->GetFirst(),histYieldAwayLam[iPtTrigg][iMult]->GetXaxis()->GetLast(),yield_Away_errorLam[iPtTrigg][iMult],"width");
      //cout<<yield_UE[iPtTrigg][iMult]<<"  "<<yield_Away[iPtTrigg][iMult]<<endl;
    }
  }
  TH1F *histYieldToMB[nPtTriggBins][nRegions];
  for (Int_t iPtTrigg = 0; iPtTrigg < 1; iPtTrigg++)
  {
    histYieldToMB[iPtTrigg][0] = new TH1F(Form("histYieldNear%d", iPtTrigg), "", 9, 0, 9);
    histYieldToMB[iPtTrigg][1] = new TH1F(Form("histYieldAway%d", iPtTrigg), "", 9, 0, 9);
    histYieldToMB[iPtTrigg][2] = new TH1F(Form("histYieldUE%d", iPtTrigg), "", 9, 0, 9);

    for(int i=0; i<9; i++){
      // Near-side yield ratio: Lam / particle
      histYieldToMB[iPtTrigg][0]->SetBinContent(9-i, yield_NearLam[iPtTrigg][i] / yield_Near[iPtTrigg][i]);

      double rel_err_A1 = yield_Near_errorLam[iPtTrigg][i] / yield_NearLam[iPtTrigg][i];  // numerator now
      double rel_err_B1 = yield_Near_error[iPtTrigg][i] / yield_Near[iPtTrigg][i];        // denominator now
      double error1 = yield_NearLam[iPtTrigg][i] / yield_Near[iPtTrigg][i] * std::sqrt(rel_err_A1 * rel_err_A1 + rel_err_B1 * rel_err_B1);
      histYieldToMB[iPtTrigg][0]->SetBinError(9-i, error1);

      // Away-side yield ratio: Lam / particle
      histYieldToMB[iPtTrigg][1]->SetBinContent(9-i, yield_AwayLam[iPtTrigg][i] / yield_Away[iPtTrigg][i]);

      double rel_err_A2 = yield_Away_errorLam[iPtTrigg][i] / yield_AwayLam[iPtTrigg][i];
      double rel_err_B2 = yield_Away_error[iPtTrigg][i] / yield_Away[iPtTrigg][i];
      double error2 = yield_AwayLam[iPtTrigg][i] / yield_Away[iPtTrigg][i] * std::sqrt(rel_err_A2 * rel_err_A2 + rel_err_B2 * rel_err_B2);
      histYieldToMB[iPtTrigg][1]->SetBinError(9-i, error2);

      // UE yield ratio: Lam / particle
      histYieldToMB[iPtTrigg][2]->SetBinContent(9-i, yield_UELam[iPtTrigg][i] / yield_UE[iPtTrigg][i]);

      double rel_err_A3 = yield_UE_errorLam[iPtTrigg][i] / yield_UELam[iPtTrigg][i];
      double rel_err_B3 = yield_UE_error[iPtTrigg][i] / yield_UE[iPtTrigg][i];
      double error3 = yield_UELam[iPtTrigg][i] / yield_UE[iPtTrigg][i] * std::sqrt(rel_err_A3 * rel_err_A3 + rel_err_B3 * rel_err_B3);
      histYieldToMB[iPtTrigg][2]->SetBinError(9-i, error3);

      //cout<<error3<<endl;
      //histYieldToMB[iPtTrigg][2]->SetBinErrorX(8-i, 0);
      gStyle->SetErrorX(0);
    
      histYieldToMB[iPtTrigg][0]->GetXaxis()->SetBinLabel(9-i, multiplicityPave[i].Data());
      histYieldToMB[iPtTrigg][1]->GetXaxis()->SetBinLabel(9-i, multiplicityPave[i].Data());
      histYieldToMB[iPtTrigg][2]->GetXaxis()->SetBinLabel(9-i, multiplicityPave[i].Data());
    }
  }
  //histYieldToMB[0][1]->Draw("EP");
  histYieldToMB[0][0]->SetLineColor(kRed);
  histYieldToMB[0][0]->SetMarkerColor(kRed);
  histYieldToMB[0][1]->SetLineColor(kBlue);
  histYieldToMB[0][1]->SetMarkerColor(kBlue);
  histYieldToMB[0][2]->SetLineColor(kGreen);
  histYieldToMB[0][2]->SetMarkerColor(kGreen);
  histYieldToMB[0][2]->SetMarkerStyle(20);
  histYieldToMB[0][2]->SetMarkerSize(0.8);
  histYieldToMB[0][1]->SetMarkerStyle(20);
  histYieldToMB[0][1]->SetMarkerSize(0.8);
  histYieldToMB[0][2]->SetMarkerSize(0.8);
  histYieldToMB[0][0]->SetMarkerStyle(20);
  histYieldToMB[0][0]->SetMarkerSize(0.8);
  histYieldToMB[0][2]->Draw("p");
  for (Int_t iPtTrigg = 0; iPtTrigg < 1; iPtTrigg++)
  {

    TCanvas *canYield = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i", iPtTrigg));
    gPad->SetBottomMargin(0.15);
    TLegend *legendYield = new TLegend(0.15, 0.5, 0.3, 0.7);
    legendYield->SetFillStyle(0);
    legendYield->SetBorderSize(0);
    legendYield->SetTextAlign(12);
    legendYield->SetTextSize(0.035);

    for (Int_t iReg = 0; iReg < nRegions; iReg++)
    {

      //Plotter::SetHist(histYieldToMB[iPtTrigg][iReg], "", markers[iPtTrigg], colRegions[iReg][2],0.05 , 0., 1., 1.);
      histYieldToMB[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0.4, 1.1);
      Plotter::SetHistAxes(histYieldToMB[iPtTrigg][iReg], "FT0M Multiplicity Percentile", "ratio Lam over K0s");
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetLabelSize(0.065);
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetLabelOffset(0.012);
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetTitleOffset(1.3);
      //histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetRange(1,8);
      histYieldToMB[iPtTrigg][iReg]->Draw("same  E1");
      //histYieldToMB[iPtTrigg][iReg]->SetFillStyle(0);
      legendYield->AddEntry(histYieldToMB[iPtTrigg][iReg], Form("%s: |#Delta#it{#eta}| < 1.1, %s", paveRegions[iReg].Data(), PhiRegions[iReg].Data()), "p");
    }
    TLegend *LegendTitle = new TLegend(0.06, 0.72, 0.47, 0.93);
    LegendTitle->SetFillStyle(0);
    LegendTitle->SetTextAlign(12);
    LegendTitle->SetTextSize(0.04);
    LegendTitle->SetBorderSize(0);
    LegendTitle->AddEntry("", "#bf{ALICE in progress}", "");
    LegendTitle->AddEntry("", Form("pp #sqrt{#it{s}} = 13.6 TeV"), "");
    LegendTitle->AddEntry("", Form("%.0f < #it{p}_{T}^{trigg} < %.0f GeV/#it{c}, |#it{#eta}^{trigg}| < 0.8, |#it{#eta}^{ass}| < 0.8", ptTriggBins[iPtTrigg], ptTriggBins[iPtTrigg + 1]), "");
    // LegendTitle->AddEntry("", Form("%s: |#Delta#it{#eta}| < 1.1 %s", paveRegions[iReg].Data(), PhiRegions[iReg].Data()), "");
    LegendTitle->Draw("");
    legendYield->Draw();
    canYield->SaveAs(Form("../../ratio/sYieldsVsMultPrel_%s_%i.pdf", particleName[iPart].Data(), iPtTrigg));
    canYield->SaveAs(Form("../../ratio/sYieldsVsMultPrel_%s_%i.png", particleName[iPart].Data(), iPtTrigg));
    canYield->SaveAs(Form("../../ratio/sYieldsVsMultPrel_%s_%i.eps", particleName[iPart].Data(), iPtTrigg));
    
  }
*/
  for (Int_t iPtTrigg = 0; iPtTrigg < 1; iPtTrigg++){
    for(Int_t iMult = 0; iMult < 9; iMult++){
      TString stringinrootraw =  Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart].Data(),variationTypes[0].Data(), particleName[iPart].Data(), multiplicityNames[iMult].Data(), iPtTrigg);
      fileYieldRaw[iPtTrigg][iMult] = new TFile(stringinrootraw, "");
      histYieldNear[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistNear");
      histYieldAway[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistAway");
      histYieldUE[iPtTrigg][iMult] = (TH1F *)fileYieldRaw[iPtTrigg][iMult]->Get("fHistUE");

      TString stringinrootLam =  Form("../data/Yields/%s/%s_23WithoutFeedDown/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart+1].Data(),variationTypes[0].Data(), particleName[iPart+1].Data(), multiplicityNames[iMult].Data(), iPtTrigg);
      fileYieldLam[iPtTrigg][iMult] = new TFile(stringinrootLam, "");
      histYieldNearLam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistNear");
      histYieldAwayLam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistAway");
      histYieldUELam[iPtTrigg][iMult] = (TH1F *)fileYieldLam[iPtTrigg][iMult]->Get("fHistUE");
    }
    for(Int_t iMult = 0; iMult < 9; iMult++){
      histYieldNearLam[iPtTrigg][iMult]->Divide(histYieldNear[iPtTrigg][iMult]);
      histYieldAwayLam[iPtTrigg][iMult]->Divide(histYieldAway[iPtTrigg][iMult]);
      histYieldUELam[iPtTrigg][iMult]->Divide(histYieldUE[iPtTrigg][iMult]);
      histYieldNearLam[iPtTrigg][iMult]->Scale(0.5);
      histYieldAwayLam[iPtTrigg][iMult]->Scale(0.5);
      histYieldUELam[iPtTrigg][iMult]->Scale(0.5);
      histYieldUELam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0,1.1);
      histYieldAwayLam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0,1.1);
      histYieldNearLam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0,1.1);
      histYieldUELam[iPtTrigg][iMult]->GetYaxis()->SetTitle("(#Lambda + #bar{#Lambda}) / 2 K^{0}_{S}");
      histYieldNearLam[iPtTrigg][iMult]->GetYaxis()->SetTitle("(#Lambda + #bar{#Lambda}) / 2 K^{0}_{S}");
      histYieldAwayLam[iPtTrigg][iMult]->GetYaxis()->SetTitle("(#Lambda + #bar{#Lambda}) / 2 K^{0}_{S}");
    }
  }
  for(Int_t iPtTrigg = 0; iPtTrigg < 1; iPtTrigg++){
    for(Int_t iMult = 0; iMult < 9; iMult++){
      TCanvas *canYield = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_Mult%s", iPtTrigg, multiplicityNames[iMult].Data()));
      histYieldUELam[iPtTrigg][iMult]->Draw("ex0");
      histYieldNearLam[iPtTrigg][iMult]->Draw("ex0 same");
      histYieldAwayLam[iPtTrigg][iMult]->Draw("ex0 same");
      TLegend *leg1 = new TLegend(0.20, 0.6, 0.40, 0.9);
      leg1->SetTextSize(0.04);
      leg1->SetBorderSize(0);
      leg1->SetFillStyle(0);
      leg1->AddEntry(histYieldNearLam[iPtTrigg][iMult], "Near Side", "pl");
      leg1->AddEntry(histYieldAwayLam[iPtTrigg][iMult], "Away Side", "pl");
      leg1->AddEntry(histYieldAwayLam[iPtTrigg][iMult], "Underlying Event", "pl");
      leg1->Draw("same");
      TPaveText *pave = new TPaveText();
      pave->SetTextFont(42);
      pave->SetTextSize(0.04);
      pave->SetFillStyle(0);
      pave->SetFillColor(0);
      pave->SetTextAlign(33);
      pave->SetBorderSize(0);
      pave->SetX1NDC(0.65);
      pave->SetX2NDC(0.90);
      pave->SetY1NDC(0.60);
      pave->SetY2NDC(0.9);
      pave->AddText("ALICE, Work in Progress");
      pave->AddText("pp, 13.6 TeV");
      pave->AddText(Form("%s",multiplicityNames[iMult].Data()));
      pave->AddText(Form("2 < #font[52]{p}^{trigg}_{T} < 4 GeV/#font[52]{c}"));
      pave->AddText("|#Delta#eta| < 1.1");
      pave->Draw("same");
      canYield->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_Mult%s.pdf", iPtTrigg, multiplicityNames[iMult].Data()));
    }
    
    TCanvas *canNear = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_Near", iPtTrigg));
    for(Int_t iMult = 0; iMult < 9; iMult++){
      histYieldNearLam[iPtTrigg][iMult]->SetMarkerColor(colors[iMult]);
      histYieldNearLam[iPtTrigg][iMult]->SetLineColor(colors[iMult]);
      histYieldNearLam[iPtTrigg][iMult]->SetMarkerStyle(styles[iMult]);
      histYieldNearLam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg1 = new TLegend(0.5, 0.55, 0.75, 0.9);
    leg1->SetTextSize(0.04);
    leg1->SetBorderSize(0);
    leg1->SetFillStyle(0);
    for(Int_t iMult = 0; iMult < 9; iMult++){
      leg1->AddEntry(histYieldNearLam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg1->Draw("same");
    TPaveText *pave = new TPaveText();
    pave->SetTextFont(42);
    pave->SetTextSize(0.04);
    pave->SetFillStyle(0);
    pave->SetFillColor(0);
    pave->SetTextAlign(33);
    pave->SetBorderSize(0);
    pave->SetX1NDC(0.75);
    pave->SetX2NDC(0.95);
    pave->SetY1NDC(0.75);
    pave->SetY2NDC(0.95);
    pave->AddText("ALICE, Work in Progress");
    pave->AddText("pp, 13.6 TeV");
    pave->AddText(Form("Near-Side"));
    pave->AddText(Form("2 < #font[52]{p}^{trigg}_{T} < 4 GeV/#font[52]{c}"));
    pave->AddText("|#Delta#eta| < 1.1");
    pave->Draw("same");
    canNear->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_Near.pdf", iPtTrigg));

    TCanvas *canAway = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_Away", iPtTrigg));
    for(Int_t iMult = 0; iMult < 9; iMult++){
      histYieldAwayLam[iPtTrigg][iMult]->SetMarkerColor(colors[iMult]);
      histYieldAwayLam[iPtTrigg][iMult]->SetLineColor(colors[iMult]);
      histYieldAwayLam[iPtTrigg][iMult]->SetMarkerStyle(styles[iMult]);
      histYieldAwayLam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg2 = new TLegend(0.5, 0.55, 0.75, 0.9);
    leg2->SetTextSize(0.04);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    for(Int_t iMult = 0; iMult < 9; iMult++){
      leg2->AddEntry(histYieldAwayLam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg2->Draw("same");
    TPaveText *pave2 = new TPaveText();
    pave2->SetTextFont(42);
    pave2->SetTextSize(0.04);
    pave2->SetFillStyle(0);
    pave2->SetFillColor(0);
    pave2->SetTextAlign(33);
    pave2->SetBorderSize(0);
    pave2->SetX1NDC(0.75);
    pave2->SetX2NDC(0.95);
    pave2->SetY1NDC(0.75);
    pave2->SetY2NDC(0.95);
    pave2->AddText("ALICE, Work in Progress");
    pave2->AddText("pp, 13.6 TeV");
    pave2->AddText(Form("Away-Side"));
    pave2->AddText(Form("2 < #font[52]{p}^{trigg}_{T} < 4 GeV/#font[52]{c}"));
    pave2->AddText("|#Delta#eta| < 1.1");
    pave2->Draw("same");
    canAway->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_Away.pdf", iPtTrigg));

    TCanvas *canUE = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_UE", iPtTrigg));
    for(Int_t iMult = 0; iMult < 9; iMult++){
      histYieldUELam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0,0.85);
      histYieldUELam[iPtTrigg][iMult]->SetMarkerColor(colors[iMult]);
      histYieldUELam[iPtTrigg][iMult]->SetLineColor(colors[iMult]);
      histYieldUELam[iPtTrigg][iMult]->SetMarkerStyle(styles[iMult]);
      histYieldUELam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg3 = new TLegend(0.50, 0.55, 0.75, 0.9);
    leg3->SetTextSize(0.04);
    leg3->SetBorderSize(0);
    leg3->SetFillStyle(0);
    for(Int_t iMult = 0; iMult < 9; iMult++){
      leg3->AddEntry(histYieldUELam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg3->Draw("same");
    TPaveText *pave3 = new TPaveText();
    pave3->SetTextFont(42);
    pave3->SetTextSize(0.035);
    pave3->SetFillStyle(0);
    pave3->SetFillColor(0);
    pave3->SetTextAlign(33);
    pave3->SetBorderSize(0);
    pave3->SetX1NDC(0.75);
    pave3->SetX2NDC(0.95);
    pave3->SetY1NDC(0.75);
    pave3->SetY2NDC(0.95);
    pave3->AddText("ALICE, Work in Progress");
    pave3->AddText("pp, 13.6 TeV");
    pave3->AddText(Form("Underlying Event"));
    pave3->AddText(Form("2 < #font[52]{p}^{trigg}_{T} < 4 GeV/#font[52]{c}"));
    pave3->AddText("|#Delta#eta| < 1.1");
    pave3->Draw("same");

    canUE->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_UE.pdf", iPtTrigg));

    TCanvas *canUERatio = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_UERatio", iPtTrigg));
    for(Int_t iMult = 1; iMult < 9; iMult++){
      histYieldUELam[iPtTrigg][iMult]->Divide(histYieldUELam[iPtTrigg][0]);
      histYieldUELam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0.4,2);
      histYieldUELam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg4 = new TLegend(0.15, 0.55, 0.55, 0.95);
    leg4->SetTextSize(0.04);
    leg4->SetBorderSize(0);
    leg4->SetFillStyle(0);
    for(Int_t iMult = 1; iMult < 9; iMult++){
      leg4->AddEntry(histYieldUELam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg4->Draw("same");
    canUERatio->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_UERatio.pdf", iPtTrigg));

    TCanvas *canAwayRatio = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_AwayRatio", iPtTrigg));
    for(Int_t iMult = 1; iMult < 9; iMult++){
      histYieldAwayLam[iPtTrigg][iMult]->Divide(histYieldAwayLam[iPtTrigg][0]);
      histYieldAwayLam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0.4,2);
      histYieldAwayLam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg5 = new TLegend(0.15, 0.55, 0.55, 0.95);
    leg5->SetTextSize(0.04);
    leg5->SetBorderSize(0);
    leg5->SetFillStyle(0);
    for(Int_t iMult = 1; iMult < 9; iMult++){
      leg5->AddEntry(histYieldAwayLam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg5->Draw("same");
    canAwayRatio->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_AwayRatio.pdf", iPtTrigg));

    TCanvas *canNearRatio = Plotter::CreateCanvas(Form("canvasPtSpectra_pttrigg%i_NearRatio", iPtTrigg));
    for(Int_t iMult = 1; iMult < 9; iMult++){
      histYieldNearLam[iPtTrigg][iMult]->Divide(histYieldNearLam[iPtTrigg][0]);
      histYieldNearLam[iPtTrigg][iMult]->GetYaxis()->SetRangeUser(0.4,2);
      histYieldNearLam[iPtTrigg][iMult]->Draw("ex0 same");
    }
    TLegend *leg6 = new TLegend(0.15, 0.55, 0.55, 0.95);
    leg6->SetTextSize(0.04);
    leg6->SetBorderSize(0);
    leg6->SetFillStyle(0);
    for(Int_t iMult = 1; iMult < 9; iMult++){
      leg6->AddEntry(histYieldNearLam[iPtTrigg][iMult], Form("%s", multiplicityNames[iMult].Data()), "pl");
    }
    leg6->Draw("same");
    canNearRatio->SaveAs(Form("../../ratio/ptSpectra_pttrigg%i_NearRatio.pdf", iPtTrigg));
  }
  //for(int i = 0; i< histYieldAwayLam[0][0]->GetXaxis()->GetNbins(); i++){
    //cout<<histYieldAwayLam[0][0]->GetBinContent(i+1)<<endl;
  //}
  //cout<<histYieldUELam[0][0]->Integral(histYieldUELam[0][0]->GetXaxis()->GetFirst(), histYieldUELam[0][0]->GetXaxis()->GetLast())<<endl;
  //cout<<histYieldUE[0][0]->Integral(histYieldUE[0][0]->GetXaxis()->GetFirst(), histYieldUE[0][0]->GetXaxis()->GetLast())<<endl;
}