#include "TFile.h"
#include "Plotter.h"
#include "ErrRatioCorr.C"

void ProduceYieldsWithSyst(Int_t iPart = 0)
{
  if (iPart > 4)
  {
    cout << "Error!!! Assoc particle not defined !!!" << endl;
    return;
  }
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  TString particleName[] = {"K0s", "Lam", "Xi", "Omega", "Pion"};
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString multiplicityNames[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-1%", "1-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  TString regions[3] = {"Near", "Away", "UE"};
  TString namesRegions[3] = {"fHistNear", "fHistAway", "fHistUE"};
  TString nameBackground[] = {"flat","long_range","flow_modulation_v2","flow_modulation_v3"};
  const Int_t nPtBins = 9;
  Double_t ptBins[]={0.,1.,2.,3.,4.,6.,8.,10.,12,15};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
  Double_t ptTriggBins[] = {2., 4., 6., 10., 50};
  // Double_t ptTriggBins[] = {0., 1., 2., 3., 100};

  TFile *file[10][4];
  TH1F *fProj[10][4][3];
  TH1F *fProjsyst[10][4][3];
  TH1F *fYieldWithSyst[10][4][3];
  //TLegend *leg = Plotter::CreateLegend(0.65, 0.95, 0.25, 0.5, 0.05);
  
  Double_t yield, erryieldSist;
  
  TFile * fFilesyst = new TFile(Form("../data/Yields/%s/WholeUncer/Uncertainty.root",particleName[iPart].Data()));
  for (Int_t iMult = 0; iMult < 9; iMult++)
  {
    for (Int_t iPtTrigg = 0; iPtTrigg < 4; iPtTrigg++)
    {
      file[iMult][iPtTrigg] = new TFile(Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg%d.root",particleName[iPart].Data(),variationTypes[0].Data(), particleName[iPart].Data(), multiplicityNames[iMult].Data(), iPtTrigg));
      TFile * fFileNew = TFile::Open (Form("../data/Yields/%s/YieldsWithSyst/YieldsWithSyst_%s_%s_ptTrigg%d.root",particleName[iPart].Data(),particleName[iPart].Data(), multiplicityNames[iMult].Data(), iPtTrigg),"RECREATE");
      for(Int_t iReg=0; iReg<3; iReg++){
        fProj[iMult][iPtTrigg][iReg] = (TH1F *)file[iMult][iPtTrigg]->Get(namesRegions[iReg].Data());
        fProjsyst[iMult][iPtTrigg][iReg] = (TH1F *)fFilesyst->Get(Form("fhistsyst_%s_%s_pttrigger%d",regions[iReg].Data(),multiplicityNames[iMult].Data(),iPtTrigg));
        fYieldWithSyst[iMult][iPtTrigg][iReg] = new TH1F(Form("fYieldWithSyst_%s_%s_pttrigger%d",regions[iReg].Data(),multiplicityNames[iMult].Data(),iPtTrigg),"",nPtBins,ptBins);
        yield = 0.;
        erryieldSist = 0.;
        for (Int_t i = 1; i <= fProj[iMult][iPtTrigg][iReg]->GetNbinsX(); i++)
        {
          yield = fProj[iMult][iPtTrigg][iReg]->GetBinContent(i);
          erryieldSist = fProj[iMult][iPtTrigg][iReg]->GetBinContent(i)*fProjsyst[iMult][iPtTrigg][iReg]->GetBinContent(i);
          fYieldWithSyst[iMult][iPtTrigg][iReg]->SetBinContent(i,yield);
          fYieldWithSyst[iMult][iPtTrigg][iReg]->SetBinError(i,erryieldSist);
        }
      }
      Plotter::SetHistAxes(fYieldWithSyst[iMult][iPtTrigg][0],"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
      Plotter::SetHist(fYieldWithSyst[iMult][iPtTrigg][0],"",20,kRed+1,1.);

      Plotter::SetHistAxes(fYieldWithSyst[iMult][iPtTrigg][1],"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
      Plotter::SetHist(fYieldWithSyst[iMult][iPtTrigg][1],"",20,kBlue+1,1.);

      Plotter::SetHistAxes(fYieldWithSyst[iMult][iPtTrigg][2],"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
      Plotter::SetHist(fYieldWithSyst[iMult][iPtTrigg][2],"",20,kGreen+1,1.);
      TCanvas *can = Plotter::CreateCanvas("c");
      gStyle->SetErrorX(0.01);
      can->GetPadSave()->SetLogy();
      fYieldWithSyst[iMult][iPtTrigg][0]->GetYaxis()->SetRangeUser(0.5*fYieldWithSyst[iMult][iPtTrigg][2]->GetMinimum(),1.5*fYieldWithSyst[iMult][iPtTrigg][0]->GetMaximum());
      fYieldWithSyst[iMult][iPtTrigg][0]->SetFillStyle(0);
      fYieldWithSyst[iMult][iPtTrigg][1]->SetFillStyle(0);
      fYieldWithSyst[iMult][iPtTrigg][2]->SetFillStyle(0);
      fYieldWithSyst[iMult][iPtTrigg][0]->DrawCopy("e2");
      fYieldWithSyst[iMult][iPtTrigg][1]->DrawCopy("e2 same");
      fYieldWithSyst[iMult][iPtTrigg][2]->DrawCopy("e2 same");
      fYieldWithSyst[iMult][iPtTrigg][0]->Write();
      fYieldWithSyst[iMult][iPtTrigg][1]->Write();
      fYieldWithSyst[iMult][iPtTrigg][2]->Write();
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
      pave->AddText("ALICE, Work in Progress");
      pave->AddText("pp, 13.6 TeV");
      pave->AddText(Form("%s",multiplicityPave[iMult].Data()));
      pave->AddText(Form("h-%s",finalNames[iPart].Data()));
      pave->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}",ptTriggBins[iPtTrigg],ptTriggBins[iPtTrigg+1]));
      pave->AddText("|#Delta#eta| < 1.1");
      pave->Draw("same");

      TLegend *leg = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
      leg->AddEntry(fYieldWithSyst[iMult][iPtTrigg][0],"Near-side, |#Delta#varphi|<#pi/2","pl");
      leg->AddEntry(fYieldWithSyst[iMult][iPtTrigg][1],"Away-side, |#Delta#varphi-#pi|<#pi/2","pl");
      leg->AddEntry(fYieldWithSyst[iMult][iPtTrigg][2],"Underlying event #times 1/50","pl");
      leg->Draw("same");
      can->SaveAs(Form("../Plots/Yields/%s/YieldsWithSyst/YieldsWithSyst_%s_%s_fullrangePeak_11_%s_ptTrigg%d.pdf",particleName[iPart].Data(),particleName[iPart].Data(),multiplicityNames[iMult].Data(),nameBackground[0].Data(),iPtTrigg));
      delete can;
      delete pave;
      delete leg;
      fFileNew->Close();
    }
  }  
}
