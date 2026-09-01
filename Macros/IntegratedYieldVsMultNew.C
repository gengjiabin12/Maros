#include "Plotter.h"
#include "TFile.h"
#include "ErrRatioCorr.C"

void IntegratedYieldVsMultNew(Int_t iPart = 1 , Int_t iReg = 2)
{

  if (iPart > 4)
  {
    cout << "Error!!! Assoc particle not defined !!!" << endl;
    return;
  }

  TString particleName[] = {"K0s", "Lam", "Xi", "Omega", "Pion"};
  Float_t particleMass[] = {0.497, 1.115, 1.321, 1.672, 0.1396};
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  // TString multiplicityNames[]={"0_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_60Mult","60_70Mult","70_80Mult","80_90Mult","90_100Mult"};
  // TString multiplicityPave[]={"0-10%","10-20%","20-30%","30-40%","40-50%","50-60%","60-70%","70-80%","80-90%","90-100%"};
  TString multiplicityNames[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityNamesShort[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-1%", "1-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString namesRegions[3] = {"fHistNear", "fHistAway", "fHistUE"};
  TString namesRegionsShort[3] = {"Near", "Away", "UE"};
  TString paveRegions[3] = {"Near-side", "Away-side", "Underlying event"};
  TString PhiRegions[3] = {"|#Delta#varphi| < #pi/2", "#pi/2 < |#Delta#varphi| < 3/2#pi", "-#pi/2 < |#Delta#varphi| < 3/2#pi"};
  Color_t colRegions[3][5] = {{kRed - 7, kRed - 4, kRed + 1, kRed + 2, kRed + 4}, {kAzure + 6, kAzure + 7, kBlue, kBlue + 1, kBlue + 3}, {kSpring + 7, kGreen + 1, kGreen + 2, kGreen + 3, kGreen + 5}};
  Int_t markers[4] = {20, 21, 29, 33};
  Double_t ptTriggBins[] = {2., 4., 6., 10., 50};
  // Double_t ptTriggBins[] = {0., 1., 2., 3., 100};

  TFile *file[10][4];
  TFile *fileSyst;
  TH1F *fProj[10][4][3];
  TH1F *fProjRelSyst[10][4][3];
  TH1F *fProjSyst[10][4][3];
  TCanvas *can[10][4][3];
  TCanvas *canMult[4][3];
  TPaveText *pave[10][4][3];
  TLegend *leg = Plotter::CreateLegend(0.65, 0.95, 0.25, 0.5, 0.05);
  Double_t yield, erryield, erryieldSist, err;

  // const char *labels[11] = {"90-100%","80-90%","70-80%","60-70%","50-60%","40-50%","30-40%","20-30%","10-20%","0-10%","MB"};
  const char *labels[9] = {"70-100%", "50-70%", "40-50%", "30-40%", "20-30%", "10-20%", "1-10%", "0-1%", "MB"};
  TH1F *histYield[4][3];
  TH1F *histYieldToMB[4][3];
  TH1F *histYieldSist[4][3];
  TH1F *histYieldSistToMB[4][3];
  for (Int_t iPtTrigg = 0; iPtTrigg < 4; iPtTrigg++)
  {
    histYield[iPtTrigg][0] = new TH1F(Form("histYieldNear%d", iPtTrigg), "", 9, 0, 9);
    histYield[iPtTrigg][1] = new TH1F(Form("histYieldAway%d", iPtTrigg), "", 9, 0, 9);
    histYield[iPtTrigg][2] = new TH1F(Form("histYieldUE%d", iPtTrigg), "", 9, 0, 9);
    histYieldSist[iPtTrigg][0] = new TH1F(Form("histYieldSistNear%d", iPtTrigg), "", 9, 0, 9);
    histYieldSist[iPtTrigg][1] = new TH1F(Form("histYieldSistAway%d", iPtTrigg), "", 9, 0, 9);
    histYieldSist[iPtTrigg][2] = new TH1F(Form("histYieldSistUE%d", iPtTrigg), "", 9, 0, 9);
  }

  TF1 *boltzmann = new TF1("boltzmann", "x*[0]*TMath::Sqrt([2]*[2]+x*x)*TMath::Exp(-TMath::Sqrt([2]*[2]+x*x)/[1])", 0, 6);
  if (iPart == 0)
  {
    boltzmann->SetParameter(0, 0.04);
    boltzmann->SetParameter(1, 0.1);
  }
  if (iPart == 4)
  {
    boltzmann->SetParameter(0, 0.1);
    boltzmann->SetParameter(1, 1.5);
  }
  boltzmann->FixParameter(2, particleMass[iPart]);

  TF1 *fermiDir = new TF1("fermiDir", "x*[0]/(TMath::Exp(TMath::Sqrt([2]*[2]+x*x)/[1])+1)", 0, 6);
  fermiDir->SetParameter(0, 1);
  fermiDir->SetParameter(1, 160);
  fermiDir->FixParameter(2, particleMass[iPart]);

  TF1 *levy = new TF1("levy", "[3]*x/([0]*[1])*(([0]-1)*([0]-2))/([0]*[1]+[2]*([0]-2))*TMath::Power(1+(TMath::Sqrt([2]*[2]+x*x)-[2])/([0]*[1]),-[0])", 0, 6);
  levy->SetParameter(0, 7);
  levy->SetParameter(1, 0.8);
  levy->FixParameter(2, particleMass[iPart]);
  levy->SetParameter(3, 0.03);

  TF1 *mT = new TF1("mT", "x*[0]*TMath::Exp(-TMath::Sqrt([2]*[2]+x*x)/[1])", 0, 6);
  mT->SetParameter(0, 0.01);
  mT->SetParameter(1, 0.7);
  mT->SetParLimits(1, 0.1, 10);
  mT->FixParameter(2, particleMass[iPart]);

  for (Int_t iMult = 0; iMult < 9; iMult++)
  {
    fileSyst = new TFile(Form("../data/Yields/%s/WholeUncer/Uncertainty.root",particleName[0].Data()));
    if (!fileSyst)
    {
      cout << "File not found" << endl;
      return;
    }
    for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++)
    {
      file[iMult][iPtTrigg] = new TFile(Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart].Data(),variationTypes[0].Data(), particleName[iPart].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      //file[iMult][iPtTrigg] = new TFile(Form("../data/Yields/%s/%s/Yields_longTrain_smoothEff_inclusiveMix_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart].Data(),variationTypes[0].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      if (!file[iMult][iPtTrigg])
      {
        cout << "File not found" << endl;
        return;
      }
      fProj[iMult][iPtTrigg][iReg] = (TH1F *)file[iMult][iPtTrigg]->Get(namesRegions[iReg].Data());
      if (!fProj[iMult][iPtTrigg][iReg])
      {
        cout << "Histogram not found" << endl;
        return;
      }
      fProj[iMult][iPtTrigg][iReg]->SetName(Form("fhist_%s_%s_%d", namesRegionsShort[iReg].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      fProjSyst[iMult][iPtTrigg][iReg] = (TH1F *)fProj[iMult][iPtTrigg][iReg]->Clone(Form("fhistSyst_%s_%s_%d", namesRegionsShort[iReg].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      fProjRelSyst[iMult][iPtTrigg][iReg] = (TH1F *)fileSyst->Get(Form("fhistsyst_%s_%s_pttrigger%d", namesRegionsShort[iReg].Data(), multiplicityNamesShort[0].Data(), iPtTrigg));
      if (!fProjRelSyst[iMult][iPtTrigg][iReg])
      {
        cout << "Histogram uncertainty not found" << endl;
        return;
      }
      can[iMult][iPtTrigg][iReg] = Plotter::CreateCanvas(Form("can%i%i%i", iMult, iPtTrigg, iReg));
      if (iReg == 2)
      {
        fProj[iMult][iPtTrigg][iReg]->Scale(50);
        fProjSyst[iMult][iPtTrigg][iReg]->Scale(50);
      }
      cout << fProj[iMult][iPtTrigg][iReg]->GetNbinsX() << " " << fProjRelSyst[iMult][iPtTrigg][iReg]->GetNbinsX() << endl;
      for (Int_t b = 1; b <= fProj[iMult][iPtTrigg][iReg]->GetNbinsX(); b++)
      {
        fProjSyst[iMult][iPtTrigg][iReg]->SetBinError(b, fProjRelSyst[iMult][iPtTrigg][iReg]->GetBinContent(b) * fProjSyst[iMult][iPtTrigg][iReg]->GetBinContent(b));
        cout<<fProjRelSyst[iMult][iPtTrigg][iReg]->GetBinContent(b)<<endl;
      }
      // fProj[iMult][iPtTrigg][iReg]->Fit(boltzmann,"mer");
      // fProj[iMult][iPtTrigg][iReg]->Fit(levy,"mer");
      // fProj[iMult][iPtTrigg][iReg]->Fit(fermiDir,"mer");
      // fProj[iMult][iPtTrigg][iReg]->Fit(mT,"mer");
      levy->SetLineColor(kBlue);
      boltzmann->SetLineColor(kMagenta);
      mT->SetLineColor(kGreen + 2);
      fProj[iMult][iPtTrigg][iReg]->GetYaxis()->SetMaxDigits(2);
      fProj[iMult][iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0, fProj[iMult][iPtTrigg][iReg]->GetMaximum() * 1.2);
      fProj[iMult][iPtTrigg][iReg]->GetXaxis()->SetRangeUser(0, 15);
      fProj[iMult][iPtTrigg][iReg]->DrawCopy();
      // fermiDir->DrawCopy("same");
      // levy->DrawCopy("same");
      // boltzmann->DrawCopy("same");
      // mT->DrawCopy("same");
      if (iMult == 0 && iReg == 0 && iPtTrigg == 0)
      {
        // leg->AddEntry(fermiDir, "Fermi-Dirac", "l");
        // leg->AddEntry(levy, "Levy-Tsallis", "l");
        // leg->AddEntry(boltzmann, "Boltzmann", "l");
        // leg->AddEntry(mT, "m_{T} scaling", "l");
      }
      // leg->Draw();

      pave[iMult][iPtTrigg][iReg] = new TPaveText();
      Plotter::SetPaveText(pave[iMult][iPtTrigg][iReg], 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.6, 0.95);
      pave[iMult][iPtTrigg][iReg]->AddText("ALICE, Work in Progress");
      pave[iMult][iPtTrigg][iReg]->AddText("pp, 13.6 TeV");
      pave[iMult][iPtTrigg][iReg]->AddText(Form("%s", multiplicityPave[iMult].Data()));
      pave[iMult][iPtTrigg][iReg]->AddText(Form("h-%s", finalNames[iPart].Data()));
      pave[iMult][iPtTrigg][iReg]->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}", ptTriggBins[iPtTrigg], ptTriggBins[iPtTrigg + 1]));
      pave[iMult][iPtTrigg][iReg]->AddText("|#Delta#eta| < 1");
      pave[iMult][iPtTrigg][iReg]->AddText(paveRegions[iReg].Data());
      pave[iMult][iPtTrigg][iReg]->Draw("same");

      // yield=fProj[iMult][iPtTrigg][iReg]->Integral(0,8,"width");
      yield = 0.;
      erryield = 0.;
      Double_t erryieldSist = 0.;
      //for (Int_t i = 1; i <= fProj[iMult][iPtTrigg][iReg]->GetNbinsX(); i++)
      for (Int_t i = 1; i <= 8; i++)
      {
        yield += fProj[iMult][iPtTrigg][iReg]->GetBinContent(i) * fProj[iMult][iPtTrigg][iReg]->GetBinWidth(i);
        erryield += pow(fProj[iMult][iPtTrigg][iReg]->GetBinError(i), 2) * pow(fProj[iMult][iPtTrigg][iReg]->GetBinWidth(i), 2);
        // assuming errors are fully correlated in pt
        erryieldSist += fProjSyst[iMult][iPtTrigg][iReg]->GetBinError(i) * fProj[iMult][iPtTrigg][iReg]->GetBinWidth(i);
        //cout<<fProjSyst[iMult][iPtTrigg][iReg]->GetBinError(i)<<" "<<fProj[iMult][iPtTrigg][iReg]->GetBinError(i)<<endl;
      }
      erryield = sqrt(erryield);
      // cout << "Rel stat error of second pt interval: " << fProj[iMult][iPtTrigg][iReg]->GetBinError(2) / fProj[iMult][iPtTrigg][iReg]->GetBinContent(2) << endl;
      cout << "Rel stat error of yield: " << erryield / yield << endl;
      cout << "Rel sist error of yield: " << erryieldSist / yield << endl;
      cout << iMult << "___" << iPtTrigg << "_____" << yield << endl;
      // yield+=fermiDir->Integral(0,0.5);
      // yield+=fermiDir->Integral(6,100);

      histYield[iPtTrigg][iReg]->SetBinContent(9 - iMult, yield);
      histYield[iPtTrigg][iReg]->SetBinError(9 - iMult, erryield);
      histYieldSist[iPtTrigg][iReg]->SetBinContent(9 - iMult, yield);
      histYieldSist[iPtTrigg][iReg]->SetBinError(9 - iMult, erryieldSist);
      histYield[iPtTrigg][iReg]->GetXaxis()->SetBinLabel(iMult + 1, labels[iMult]);

      //can[iMult][iPtTrigg][iReg]->SaveAs(Form("../../FitPt%s/Ptspectrum_%s_%s_ptTrigg%d.pdf", particleName[iPart].Data(), namesRegions[iReg].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      can[iMult][iPtTrigg][iReg]->Close();
      if (iMult == 0)
      {
        // canMult[iPtTrigg][iReg] = Plotter::CreateCanvas(Form("canMult%i%i", iPtTrigg, iReg));
        canMult[iPtTrigg][iReg] = new TCanvas(Form("canMult_pttrigg%i_ireg%i", iPtTrigg, iReg), Form("canMult_pttrigg%i_", iPtTrigg) + paveRegions[iReg], 1400, 800);
        canMult[iPtTrigg][iReg]->Divide(5, 2);
      }
      canMult[iPtTrigg][iReg]->cd(iMult + 1);
      canMult[iPtTrigg][iReg]->cd(iMult + 1)->SetLogy();
      fProj[iMult][iPtTrigg][iReg]->GetYaxis()->SetRangeUser(1e-8, fProj[iMult][iPtTrigg][iReg]->GetMaximum() * 5);
      fProj[iMult][iPtTrigg][iReg]->DrawCopy();
    }
  }
  TLegend *legPtTrigg = Plotter::CreateLegend(0.2, 0.3, 0.7, 0.9, 0.04);
  TCanvas *canYield = Plotter::CreateCanvas(Form("canY"));

  for (Int_t iPtTrigg = 0; iPtTrigg < 3; iPtTrigg++)
  {
    Plotter::SetHist(histYield[iPtTrigg][iReg], "", markers[iPtTrigg], colRegions[iReg][iPtTrigg], 1.);
    Plotter::SetHist(histYieldSist[iPtTrigg][iReg], "", markers[iPtTrigg], colRegions[iReg][iPtTrigg], 1.);
    // histYield[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0.8 * histYield[0][iReg]->GetMinimum(), 1.6 * histYield[3][iReg]->GetMaximum());
    if (iReg == 0)
      histYield[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0, 0.35);
    else if (iReg == 1)
      histYield[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0, 0.35);
    else if (iReg == 2)
      histYield[iPtTrigg][iReg]->GetYaxis()->SetRangeUser(0, 3);
    if (iPtTrigg == 0)
    {
      Plotter::SetHistAxes(histYield[iPtTrigg][iReg], "", "Y");
      histYield[iPtTrigg][iReg]->DrawCopy("E");
    }
    else
      histYield[iPtTrigg][iReg]->DrawCopy("same E");
    //histYieldSist[iPtTrigg][iReg]->SetFillStyle(0);
    //histYieldSist[iPtTrigg][iReg]->DrawCopy("same e2");
    legPtTrigg->AddEntry(histYield[iPtTrigg][iReg], Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}", ptTriggBins[iPtTrigg], ptTriggBins[iPtTrigg + 1]), "p");
  }

  TPaveText *paveYields = new TPaveText();
  Plotter::SetPaveText(paveYields, 42, 0.04, 0, 0, 33, 0, 0.7, 0.95, 0.6, 0.90);
  paveYields->AddText("ALICE, Work in Progress");
  paveYields->AddText("pp, 5.36 TeV");
  // paveYields->AddText(Form("h-%s, |#Delta#it{#eta}| < 1.1", finalNames[iPart].Data()));
  paveYields->AddText(Form("h-%s, |#it{#eta}_{trigg}| < 0.8, |#it{#eta}_{%s}| < 0.8", finalNames[iPart].Data(), finalNames[iPart].Data()));
  paveYields->AddText(Form("%s: |#Delta#it{#eta}| < 1.1 %s", paveRegions[iReg].Data(), PhiRegions[iReg].Data()));
  // paveYields->AddText(Form("|#it{#eta}_{trigg}| < 0.8, |#it{#eta}_{%s}| < 0.8", finalNames[iPart].Data()));
  paveYields->Draw("same");
  legPtTrigg->Draw();
  canYield->SaveAs(Form("../Plots/YieldsVsMult_%s_%s.pdf", particleName[iPart].Data(), paveRegions[iReg].Data()));
  canYield->SaveAs(Form("../Plots/YieldsVsMult_%s_%s.png", particleName[iPart].Data(), paveRegions[iReg].Data()));
}
