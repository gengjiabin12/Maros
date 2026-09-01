#include "Plotter.h"
#include "TFile.h"
#include "ErrRatioCorr.C"

void IntegratedYieldVsMultRatio(Int_t iPart = 0)
{
  
  TString particleName[] = {"K0s", "Lam", "Xi", "Omega", "Pion"};
  Float_t particleMass[] = {0.497, 1.115, 1.321, 1.672, 0.1396};
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  // TString multiplicityNames[]={"0_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_60Mult","60_70Mult","70_80Mult","80_90Mult","90_100Mult"};
  // TString multiplicityPave[]={"0-10%","10-20%","20-30%","30-40%","40-50%","50-60%","60-70%","70-80%","80-90%","90-100%"};
  //TString multiplicityNames[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityNames[] = {"MB", "0.01_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};

  TString multiplicityPave[] = {"MB", "0-1%", "1-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString namesRegions[3] = {"fHistNear", "fHistAway", "fHistUE"};
  TString paveRegions[3] = {"Near-side", "Away-side", "Underlying event"};
  TString regions[3] = {"Near", "Away", "UE"};
  TString PhiRegions[3] = {"|#Delta#varphi| < #pi/2", "#pi/2 < |#Delta#varphi| < 3/2#pi", "-#pi/2 < |#Delta#varphi| < 3/2#pi"};
  Color_t colRegions[3][4] = {{kRed - 4, kRed + 1, kRed + 2, kRed - 3}, {kAzure + 7, kBlue, kBlue + 1, kAzure + 3}, {kGreen + 1, kGreen + 2, kGreen + 3, kGreen + 4}};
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
  TFile *fileYield[nRegions];
  TFile *fileYieldRaw[nPtTriggBins][9];
  TH1F *histYieldNear[nPtTriggBins][9];
  TH1F *histYieldAway[nPtTriggBins][9];
  TH1F *histYieldUE[nPtTriggBins][9];
  Double_t yield_UE[nPtTriggBins][9];
  Double_t yield_UE_error[nPtTriggBins][9];
  Double_t yield_Near[nPtTriggBins][9];
  Double_t yield_Near_error[nPtTriggBins][9];
  Double_t yield_Away[nPtTriggBins][9];
  Double_t yield_Away_error[nPtTriggBins][9];

  //TString histoName[nRegions] = {"histYieldNearToMB", "histYieldAwayToMB", "histYieldUEToMB"};

  for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++){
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
    }
  }
  TH1F *histYieldToMB[nPtTriggBins][nRegions];
  for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++)
  {
    histYieldToMB[iPtTrigg][0] = new TH1F(Form("histYieldNear%d", iPtTrigg), "", 8, 0, 8);
    histYieldToMB[iPtTrigg][1] = new TH1F(Form("histYieldAway%d", iPtTrigg), "", 8, 0, 8);
    histYieldToMB[iPtTrigg][2] = new TH1F(Form("histYieldUE%d", iPtTrigg), "", 8, 0, 8);

    for(int i=0; i<8; i++){
      histYieldToMB[iPtTrigg][0]->SetBinContent(8-i, yield_Near[iPtTrigg][i+1]/yield_Near[iPtTrigg][0]);
      //cout<<yield_Near[iPtTrigg][i]/yield_Near[iPtTrigg][0]<<endl;
      histYieldToMB[iPtTrigg][1]->SetBinContent(8-i, yield_Away[iPtTrigg][i+1]/yield_Away[iPtTrigg][0]);
      histYieldToMB[iPtTrigg][2]->SetBinContent(8-i, yield_UE[iPtTrigg][i+1]/yield_UE[iPtTrigg][0]);

      double rel_err_A1 = yield_Near_error[iPtTrigg][i+1] / yield_Near[iPtTrigg][i+1];
      double rel_err_B1 = yield_Near_error[iPtTrigg][0] / yield_Near[iPtTrigg][0];
      double error1 = yield_Near[iPtTrigg][i+1]/yield_Near[iPtTrigg][0] * std::sqrt(rel_err_A1 * rel_err_A1 + rel_err_B1 * rel_err_B1);
      histYieldToMB[iPtTrigg][0]->SetBinError(8-i, error1);

      double rel_err_A2 = yield_Away_error[iPtTrigg][i+1] / yield_Away[iPtTrigg][i+1];
      double rel_err_B2 = yield_Away_error[iPtTrigg][0] / yield_Away[iPtTrigg][0];
      double error2 = yield_Away[iPtTrigg][i+1]/yield_Away[iPtTrigg][0] * std::sqrt(rel_err_A2 * rel_err_A2 + rel_err_B2 * rel_err_B2);
      histYieldToMB[iPtTrigg][1]->SetBinError(8-i, error2);

      double rel_err_A3 = yield_UE_error[iPtTrigg][i+1] / yield_UE[iPtTrigg][i+1];
      double rel_err_B3 = yield_UE_error[iPtTrigg][0] / yield_UE[iPtTrigg][0];
      double error3 = yield_UE[iPtTrigg][i+1]/yield_UE[iPtTrigg][0] * std::sqrt(rel_err_A3 * rel_err_A3 + rel_err_B3 * rel_err_B3);
      histYieldToMB[iPtTrigg][2]->SetBinError(8-i, error3);
      //cout<<error3<<endl;
      //histYieldToMB[iPtTrigg][2]->SetBinErrorX(8-i, 0);
      gStyle->SetErrorX(0);
    
      histYieldToMB[iPtTrigg][0]->GetXaxis()->SetBinLabel(8-i, multiplicityPave[i+1].Data());
      histYieldToMB[iPtTrigg][1]->GetXaxis()->SetBinLabel(8-i, multiplicityPave[i+1].Data());
      histYieldToMB[iPtTrigg][2]->GetXaxis()->SetBinLabel(8-i, multiplicityPave[i+1].Data());
    }
  }
  for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++){
    histYieldToMB[iPtTrigg][0]->SetMarkerColor(kRed);
    histYieldToMB[iPtTrigg][1]->SetLineColor(kBlue);
    histYieldToMB[iPtTrigg][1]->SetMarkerColor(kBlue);
    histYieldToMB[iPtTrigg][2]->SetLineColor(kGreen);
    histYieldToMB[iPtTrigg][2]->SetMarkerColor(kGreen);
    histYieldToMB[iPtTrigg][2]->SetMarkerStyle(20);
    histYieldToMB[iPtTrigg][2]->SetMarkerSize(0.8);
    histYieldToMB[iPtTrigg][1]->SetMarkerStyle(20);
    histYieldToMB[iPtTrigg][1]->SetMarkerSize(0.8);
    histYieldToMB[iPtTrigg][2]->SetMarkerSize(0.8);
    histYieldToMB[iPtTrigg][0]->SetMarkerStyle(20);
    histYieldToMB[iPtTrigg][0]->SetMarkerSize(0.8);
  }
  TFile * fFileNew = TFile::Open (Form("../../ratio/ratioHist.root"),"RECREATE");

  for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++)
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
      histYieldToMB[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0, 3.5);
      Plotter::SetHistAxes(histYieldToMB[iPtTrigg][iReg], "FT0M Multiplicity Percentile", "Yield ratio to 0#minus100%");
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetLabelSize(0.065);
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetLabelOffset(0.012);
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetTitleOffset(1.3);
      histYieldToMB[iPtTrigg][iReg]->GetXaxis()->SetRange(1,8);
      histYieldToMB[iPtTrigg][iReg]->Draw("same  E1");
      histYieldToMB[iPtTrigg][iReg]->Write(Form("fHistRatio_pttrigger_%d_iReg%d",iPtTrigg,iReg));
      //histYieldToMB[iPtTrigg][iReg]->SetFillStyle(0);
      legendYield->AddEntry(histYieldToMB[iPtTrigg][iReg], Form("%s: |#Delta#it{#eta}| < 1.1, %s", paveRegions[iReg].Data(), PhiRegions[iReg].Data()), "p");
    }
    TLegend *LegendTitle = new TLegend(0.06, 0.72, 0.47, 0.93);
    LegendTitle->SetFillStyle(0);
    LegendTitle->SetTextAlign(12);
    LegendTitle->SetTextSize(0.04);
    LegendTitle->SetBorderSize(0);
    LegendTitle->AddEntry("", "#bf{ALICE in progress}", "");
    LegendTitle->AddEntry("", Form("pp #sqrt{#it{s}} = 13.6 TeV, h#minus%s correlation", finalNames[iPart].Data()), "");
    LegendTitle->AddEntry("", Form("%.0f < #it{p}_{T}^{trigg} < %.0f GeV/#it{c}, |#it{#eta}^{trigg}| < 0.8, |#it{#eta}^{%s}| < 0.8", ptTriggBins[iPtTrigg], ptTriggBins[iPtTrigg + 1], finalNames[iPart].Data()), "");
    // LegendTitle->AddEntry("", Form("%s: |#Delta#it{#eta}| < 1.1 %s", paveRegions[iReg].Data(), PhiRegions[iReg].Data()), "");
    LegendTitle->Draw("");
    legendYield->Draw();
    canYield->SaveAs(Form("../../ratio/YieldsVsMultPrel_%s_%i.pdf", particleName[iPart].Data(), iPtTrigg));
    canYield->SaveAs(Form("../../ratio/YieldsVsMultPrel_%s_%i.png", particleName[iPart].Data(), iPtTrigg));
    //canYield->SaveAs(Form("../../ratio/YieldsVsMultPrel_%s_%i.eps", particleName[iPart].Data(), iPtTrigg));
    
  }

  
}