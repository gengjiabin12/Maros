#include "Plotter.h"

TH1F * GetBachgroundHist(TH1F* hist);
TH1F * GetBachgroundHisteta(TH1F* hist);
TH2F * GetBachgroundHist2F(TH1F* hist,TH2F* hist2f);

void YieldsRatio( Int_t part=1 ,Int_t ptTriggBin = 0, Int_t multClass =0){

  TString particle[8]={"Pion","K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus"};
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  TString finalNames[]={"Pion","K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})"};
  TString nameSave[]={"Pion","K0s","Lam","Xi","Omega"};
  TString multiplicityNames[]={"MB","0_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityPave[]={"MB","0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString ptBinRange[9] = {"0-1","1-2","2-3","3-4","4-6","6-8","8-10","10-12","12-15"};
  TString nameBackground[] = {"flat","long_range","flow_modulation_v2","flow_modulation_v3"};
  TString ptTriggerBinRange[4] = {"2-4","4-6","6-10","10-50"};
  Int_t nFile = sizeof(variationTypes) / sizeof(TString);
  TFile * fFile[nFile];
  //TFile * fFile = TFile::Open(Form("~/Desktop/1/Yields_%s_Mult_1.root",nameSave[part].Data()));
  for (Int_t itype = 0; itype < nFile; itype++) {
    fFile[itype] = TFile::Open(Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_%s_ptTrigg%d.root",nameSave[part].Data(),variationTypes[itype].Data(),nameSave[part].Data(),multiplicityNames[multClass].Data(),nameBackground[0].Data(),ptTriggBin));
    }
  const Int_t nPtBins = 9;
  const Int_t nPtTriggerBins = 4;
  Double_t ptBins[nPtBins+1]={0.,1.,2.,3.,4.,6.,8.,10.,12.,15.};
  Double_t ptTriggBins[]={2.,4.,6.,10.,100};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
  TH1F * fHistGenWithBg[nPtBins][nPtTriggerBins];
  TH1F * fHistRecWithBg[nPtBins][nPtTriggerBins];
  TH1F * fHistGenWithoutBg[nPtBins][nPtTriggerBins];
  TH1F * fHistRecWithoutBg[nPtBins][nPtTriggerBins];

  TH1D * fHistNear[nFile];
  TH1D * fHistNear_[6];
  TH1D * fHistAway[nFile];
  TH1D * fHistAway_[6];
  TH1D * fHistUE[nFile];
  TH1D * fHistUE_[6];
  
  for (Int_t itype = 0; itype < nFile; itype++) {
    fHistNear[itype] = (TH1D*) fFile[itype]->Get("fHistNear");
    fHistAway[itype] = (TH1D*) fFile[itype]->Get("fHistAway");
    fHistUE[itype] = (TH1D*) fFile[itype]->Get("fHistUE");
    }
  TFile * fFileNew = TFile::Open (Form("../data/Yields/%s/YieldsCompare_%s_%s_ptTrigg%s.root",nameSave[part].Data(),nameSave[part].Data(),multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()),"RECREATE");
/////For K0Loose and K0Tight

    TCanvas *can1 = Plotter::CreateCanvas("c1");
    fHistNear_[0] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[0]->SetMarkerStyle(20);
    fHistNear[1]->SetMarkerStyle(20);
    fHistNear_[0]->SetMarkerColor(kRed);
    fHistNear_[0]->SetLineColor(kRed);
    fHistNear[1]->SetMarkerColor(kBlack);
    fHistNear[1]->SetLineColor(kBlack);
    fHistNear[2]->SetMarkerStyle(20);
    fHistNear[2]->SetMarkerColor(kBlue);
    fHistNear[2]->SetLineColor(kBlue);
    
    fHistNear[1]->Divide(fHistNear[0]);
    fHistNear[2]->Divide(fHistNear[0]);
    fHistNear_[0]->Divide(fHistNear[0]);
    fHistNear_[0]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[0]->DrawCopy("");
    fHistNear[2]->DrawCopy("p same");
    fHistNear[1]->DrawCopy("p same");
    TPaveText *pave1 = new TPaveText();
    Plotter::SetPaveText(pave1,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave1->AddText("pp, 13.6 TeV");
    pave1->AddText(Form("h-%s",finalNames[part].Data()));
    pave1->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave1->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave1->AddText("|#Delta#eta| < 1.0");
    pave1->Draw("same");
    TLegend *leg1 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg1->AddEntry(fHistNear_[0],"Near-side Default","pl");
    leg1->AddEntry(fHistNear[1],"Near-side K0Loose","pl");
    leg1->AddEntry(fHistNear[2],"Near-side K0Tight","pl");
    leg1->Draw("same");
    can1->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_K0Loose_K0Tight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For MassTight and MassLoose
    TCanvas *can2 = Plotter::CreateCanvas("c2");
    fHistNear_[1] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[1]->SetMarkerStyle(20);
    fHistNear[3]->SetMarkerStyle(20);
    fHistNear[4]->SetMarkerStyle(20);
    fHistNear_[1]->SetMarkerColor(kRed);
    fHistNear_[1]->SetLineColor(kRed);
    fHistNear[3]->SetMarkerColor(kBlack);
    fHistNear[3]->SetLineColor(kBlack);
    fHistNear[4]->SetMarkerColor(kBlue);
    fHistNear[4]->SetLineColor(kBlue);
    
    fHistNear[3]->Divide(fHistNear[0]);
    fHistNear[4]->Divide(fHistNear[0]);
    fHistNear_[1]->Divide(fHistNear[0]);
    fHistNear_[1]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[1]->DrawCopy("");
    fHistNear[3]->DrawCopy("p same");
    fHistNear[4]->DrawCopy("p same");
    TPaveText *pave2 = new TPaveText();
    Plotter::SetPaveText(pave2,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave2->AddText("pp, 13.6 TeV");
    pave2->AddText(Form("h-%s",finalNames[part].Data()));
    pave2->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave2->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave2->AddText("|#Delta#eta| < 1.0");
    pave2->Draw("same");
    TLegend *leg2 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg2->AddEntry(fHistNear_[1],"Near-side Default","pl");
    leg2->AddEntry(fHistNear[3],"Near-side MassTight","pl");
    leg2->AddEntry(fHistNear[4],"Near-side MassLoose","pl");
    leg2->Draw("same");
    can2->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_MassTight_MassLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For PVAcceptanceTight
    TCanvas *can3 = Plotter::CreateCanvas("c3");
    fHistNear_[2] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[2]->SetMarkerStyle(20);
    fHistNear[5]->SetMarkerStyle(20);
    fHistNear_[2]->SetMarkerColor(kRed);
    fHistNear_[2]->SetLineColor(kRed);
    fHistNear[5]->SetMarkerColor(kBlack);
    fHistNear[5]->SetLineColor(kBlack);
    
    fHistNear[5]->Divide(fHistNear[0]);
    fHistNear_[2]->Divide(fHistNear[0]);
    fHistNear_[2]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[2]->DrawCopy("");
    fHistNear[5]->DrawCopy("p same");
    TPaveText *pave3 = new TPaveText();
    Plotter::SetPaveText(pave3,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave3->AddText("pp, 13.6 TeV");
    pave3->AddText(Form("h-%s",finalNames[part].Data()));
    pave3->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave3->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave3->AddText("|#Delta#eta| < 1.0");
    pave3->Draw("same");
    TLegend *leg3 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg3->AddEntry(fHistNear_[2],"Near-side Default","pl");
    leg3->AddEntry(fHistNear[5],"Near-side PVAcceptanceTight","pl");
    leg3->Draw("same");
    can3->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_PVAcceptanceTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCcrossedRowsTriggerTight and TPCcrossedRowsAssociatedTight
    TCanvas *can4 = Plotter::CreateCanvas("c4");
    fHistNear_[3] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[3]->SetMarkerStyle(20);
    fHistNear[6]->SetMarkerStyle(20);
    fHistNear[7]->SetMarkerStyle(20);
    fHistNear_[3]->SetMarkerColor(kRed);
    fHistNear_[3]->SetLineColor(kRed);
    fHistNear[6]->SetMarkerColor(kBlack);
    fHistNear[6]->SetLineColor(kBlack);
    fHistNear[7]->SetMarkerColor(kBlue);
    fHistNear[7]->SetLineColor(kBlue);
    
    fHistNear[6]->Divide(fHistNear[0]);
    fHistNear[7]->Divide(fHistNear[0]);
    fHistNear_[3]->Divide(fHistNear[0]);
    fHistNear_[3]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[3]->DrawCopy("");
    fHistNear[6]->DrawCopy("p same");
    fHistNear[7]->DrawCopy("p same");
    TPaveText *pave4 = new TPaveText();
    Plotter::SetPaveText(pave4,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave4->AddText("pp, 13.6 TeV");
    pave4->AddText(Form("h-%s",finalNames[part].Data()));
    pave4->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave4->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave4->AddText("|#Delta#eta| < 1.0");
    pave4->Draw("same");
    TLegend *leg4 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg4->AddEntry(fHistNear_[3],"Near-side Default","pl");
    leg4->AddEntry(fHistNear[6],"Near-side TPCcrossedRowsTriggerTight","pl");
    leg4->AddEntry(fHistNear[7],"Near-side TPCcrossedRowsAssociatedTight","pl");
    leg4->Draw("same");
    can4->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_TPCcrossedRowsTriggerTight_TPCcrossedRowsAssociatedTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TriggDCATight
    TCanvas *can5 = Plotter::CreateCanvas("c5");
    fHistNear_[4] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[4]->SetMarkerStyle(20);
    fHistNear[8]->SetMarkerStyle(20);
    fHistNear_[4]->SetMarkerColor(kRed);
    fHistNear_[4]->SetLineColor(kRed);
    fHistNear[8]->SetMarkerColor(kBlack);
    fHistNear[8]->SetLineColor(kBlack);
    
    fHistNear[8]->Divide(fHistNear[0]);
    fHistNear_[4]->Divide(fHistNear[0]);
    fHistNear_[4]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[4]->DrawCopy("");
    fHistNear[8]->DrawCopy("p same");
    TPaveText *pave5 = new TPaveText();
    Plotter::SetPaveText(pave5,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave5->AddText("pp, 13.6 TeV");
    pave5->AddText(Form("h-%s",finalNames[part].Data()));
    pave5->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave5->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave5->AddText("|#Delta#eta| < 1.0");
    pave5->Draw("same");
    TLegend *leg5 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg5->AddEntry(fHistNear_[4] ,"Near-side Default","pl");
    leg5->AddEntry(fHistNear[8],"Near-side TriggDCATight","pl");
    leg5->Draw("same");
    can5->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_TriggDCATight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCPIDTight and TPCPIDLoose
    TCanvas *can6 = Plotter::CreateCanvas("c6");
    fHistNear_[5] = (TH1D *)fHistNear[0]->Clone();
    fHistNear_[5]->SetMarkerStyle(20);
    fHistNear[9]->SetMarkerStyle(20);
    fHistNear[10]->SetMarkerStyle(20);
    fHistNear_[5]->SetMarkerColor(kRed);
    fHistNear_[5]->SetLineColor(kRed);
    fHistNear[9]->SetMarkerColor(kBlack);
    fHistNear[9]->SetLineColor(kBlack);
    fHistNear[10]->SetMarkerColor(kBlue);
    fHistNear[10]->SetLineColor(kBlue);
    
    fHistNear[10]->Divide(fHistNear[0]);
    fHistNear[9]->Divide(fHistNear[0]);
    fHistNear_[5]->Divide(fHistNear[0]);
    fHistNear_[5]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistNear_[5]->DrawCopy("");
    fHistNear[9]->DrawCopy("p same");
    fHistNear[10]->DrawCopy("p same");
    TPaveText *pave6 = new TPaveText();
    Plotter::SetPaveText(pave6,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave6->AddText("pp, 13.6 TeV");
    pave6->AddText(Form("h-%s",finalNames[part].Data()));
    pave6->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave6->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave6->AddText("|#Delta#eta| < 1.0");
    pave6->Draw("same");
    TLegend *leg6 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg6->AddEntry(fHistNear_[5],"Near-side Default","pl");
    leg6->AddEntry(fHistNear[9],"Near-side TPCPIDTight","pl");
    leg6->AddEntry(fHistNear[10],"Near-side TPCPIDLoose","pl");
    leg6->Draw("same");
    can6->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Near_TPCPIDTight_TPCPIDLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

/////For K0Loose and K0Tight
    TCanvas *can7 = Plotter::CreateCanvas("c7");
    fHistAway_[0] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[0]->SetMarkerStyle(20);
    fHistAway[1]->SetMarkerStyle(20);
    fHistAway_[0]->SetMarkerColor(kRed);
    fHistAway_[0]->SetLineColor(kRed);
    fHistAway[1]->SetMarkerColor(kBlack);
    fHistAway[1]->SetLineColor(kBlack);
    fHistAway[2]->SetMarkerStyle(20);
    fHistAway[2]->SetMarkerColor(kBlue);
    fHistAway[2]->SetLineColor(kBlue);
    
    fHistAway[1]->Divide(fHistAway[0]);
    fHistAway[2]->Divide(fHistAway[0]);
    fHistAway_[0]->Divide(fHistAway[0]);
    fHistAway_[0]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[0]->DrawCopy("");
    fHistAway[2]->DrawCopy("p same");
    fHistAway[1]->DrawCopy("p same");
    TPaveText *pave7 = new TPaveText();
    Plotter::SetPaveText(pave7,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave7->AddText("pp, 13.6 TeV");
    pave7->AddText(Form("h-%s",finalNames[part].Data()));
    pave7->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave7->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave7->AddText("|#Delta#eta| < 1.0");
    pave7->Draw("same");
    TLegend *leg7 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg7->AddEntry(fHistAway_[0],"Away-side Default","pl");
    leg7->AddEntry(fHistAway[1],"Away-side K0Loose","pl");
    leg7->AddEntry(fHistAway[2],"Away-side K0Tight","pl");
    leg7->Draw("same");
    can7->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_K0Loose_K0Tight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For MassTight and MassLoose
    TCanvas *can8 = Plotter::CreateCanvas("c8");
    fHistAway_[1] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[1]->SetMarkerStyle(20);
    fHistAway[3]->SetMarkerStyle(20);
    fHistAway[4]->SetMarkerStyle(20);
    fHistAway_[1]->SetMarkerColor(kRed);
    fHistAway_[1]->SetLineColor(kRed);
    fHistAway[3]->SetMarkerColor(kBlack);
    fHistAway[3]->SetLineColor(kBlack);
    fHistAway[4]->SetMarkerColor(kBlue);
    fHistAway[4]->SetLineColor(kBlue);
    
    fHistAway[3]->Divide(fHistAway[0]);
    fHistAway[4]->Divide(fHistAway[0]);
    fHistAway_[1]->Divide(fHistAway[0]);
    fHistAway_[1]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[1]->DrawCopy("");
    fHistAway[3]->DrawCopy("p same");
    fHistAway[4]->DrawCopy("p same");
    TPaveText *pave8 = new TPaveText();
    Plotter::SetPaveText(pave8,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave8->AddText("pp, 13.6 TeV");
    pave8->AddText(Form("h-%s",finalNames[part].Data()));
    pave8->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave8->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave8->AddText("|#Delta#eta| < 1.0");
    pave8->Draw("same");
    TLegend *leg8 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg8->AddEntry(fHistAway_[1],"Away-side Default","pl");
    leg8->AddEntry(fHistAway[3],"Away-side MassTight","pl");
    leg8->AddEntry(fHistAway[4],"Away-side MassLoose","pl");
    leg8->Draw("same");
    can8->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_MassTight_MassLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For PVAcceptanceTight
    TCanvas *can9 = Plotter::CreateCanvas("c9");
    fHistAway_[2] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[2]->SetMarkerStyle(20);
    fHistAway[5]->SetMarkerStyle(20);
    fHistAway_[2]->SetMarkerColor(kRed);
    fHistAway_[2]->SetLineColor(kRed);
    fHistAway[5]->SetMarkerColor(kBlack);
    fHistAway[5]->SetLineColor(kBlack);
    
    fHistAway[5]->Divide(fHistAway[0]);
    fHistAway_[2]->Divide(fHistAway[0]);
    fHistAway_[2]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[2]->DrawCopy("");
    fHistAway[5]->DrawCopy("p same");
    TPaveText *pave9 = new TPaveText();
    Plotter::SetPaveText(pave9,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave9->AddText("pp, 13.6 TeV");
    pave9->AddText(Form("h-%s",finalNames[part].Data()));
    pave9->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave9->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave9->AddText("|#Delta#eta| < 1.0");
    pave9->Draw("same");
    TLegend *leg9 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg9->AddEntry(fHistAway_[2],"Away-side Default","pl");
    leg9->AddEntry(fHistAway[5],"Away-side PVAcceptanceTight","pl");
    leg9->Draw("same");
    can9->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_PVAcceptanceTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCcrossedRowsTriggerTight and TPCcrossedRowsAssociatedTight
    TCanvas *can10 = Plotter::CreateCanvas("c10");
    fHistAway_[3] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[3]->SetMarkerStyle(20);
    fHistAway[6]->SetMarkerStyle(20);
    fHistAway[7]->SetMarkerStyle(20);
    fHistAway_[3]->SetMarkerColor(kRed);
    fHistAway_[3]->SetLineColor(kRed);
    fHistAway[6]->SetMarkerColor(kBlack);
    fHistAway[6]->SetLineColor(kBlack);
    fHistAway[7]->SetMarkerColor(kBlue);
    fHistAway[7]->SetLineColor(kBlue);
    
    fHistAway[6]->Divide(fHistAway[0]);
    fHistAway[7]->Divide(fHistAway[0]);
    fHistAway_[3]->Divide(fHistAway[0]);
    fHistAway_[3]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[3]->DrawCopy("");
    fHistAway[6]->DrawCopy("p same");
    fHistAway[7]->DrawCopy("p same");
    TPaveText *pave10 = new TPaveText();
    Plotter::SetPaveText(pave10,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave10->AddText("pp, 13.6 TeV");
    pave10->AddText(Form("h-%s",finalNames[part].Data()));
    pave10->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave10->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave10->AddText("|#Delta#eta| < 1.0");
    pave10->Draw("same");
    TLegend *leg10 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg10->AddEntry(fHistAway_[3],"Away-side Default","pl");
    leg10->AddEntry(fHistAway[6],"Away-side TPCcrossedRowsTriggerTight","pl");
    leg10->AddEntry(fHistAway[7],"Away-side TPCcrossedRowsAssociatedTight","pl");
    leg10->Draw("same");
    can10->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_TPCcrossedRowsTriggerTight_TPCcrossedRowsAssociatedTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TriggDCATight
    TCanvas *can11 = Plotter::CreateCanvas("c11");
    fHistAway_[4] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[4]->SetMarkerStyle(20);
    fHistAway[8]->SetMarkerStyle(20);
    fHistAway_[4]->SetMarkerColor(kRed);
    fHistAway_[4]->SetLineColor(kRed);
    fHistAway[8]->SetMarkerColor(kBlack);
    fHistAway[8]->SetLineColor(kBlack);
    
    fHistAway[8]->Divide(fHistAway[0]);
    fHistAway_[4]->Divide(fHistAway[0]);
    fHistAway_[4]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[4]->DrawCopy("");
    fHistAway[8]->DrawCopy("p same");
    TPaveText *pave11 = new TPaveText();
    Plotter::SetPaveText(pave11,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave11->AddText("pp, 13.6 TeV");
    pave11->AddText(Form("h-%s",finalNames[part].Data()));
    pave11->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave11->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave11->AddText("|#Delta#eta| < 1.0");
    pave11->Draw("same");
    TLegend *leg11 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg11->AddEntry(fHistAway_[4],"Away-side Default","pl");
    leg11->AddEntry(fHistAway[8],"Away-side TriggDCATight","pl");
    leg11->Draw("same");
    can11->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_TriggDCATight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCPIDTight and TPCPIDLoose
    TCanvas *can12 = Plotter::CreateCanvas("c12");
    fHistAway_[5] = (TH1D *)fHistAway[0]->Clone();
    fHistAway_[5]->SetMarkerStyle(20);
    fHistAway[9]->SetMarkerStyle(20);
    fHistAway[10]->SetMarkerStyle(20);
    fHistAway_[5]->SetMarkerColor(kRed);
    fHistAway_[5]->SetLineColor(kRed);
    fHistAway[9]->SetMarkerColor(kBlack);
    fHistAway[9]->SetLineColor(kBlack);
    fHistAway[10]->SetMarkerColor(kBlue);
    fHistAway[10]->SetLineColor(kBlue);
    
    fHistAway[10]->Divide(fHistAway[0]);
    fHistAway[9]->Divide(fHistAway[0]);
    fHistAway_[5]->Divide(fHistAway[0]);
    fHistAway_[5]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistAway_[5]->DrawCopy("");
    fHistAway[9]->DrawCopy("p same");
    fHistAway[10]->DrawCopy("p same");
    TPaveText *pave12 = new TPaveText();
    Plotter::SetPaveText(pave12,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave12->AddText("pp, 13.6 TeV");
    pave12->AddText(Form("h-%s",finalNames[part].Data()));
    pave12->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave12->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave12->AddText("|#Delta#eta| < 1.0");
    pave12->Draw("same");
    TLegend *leg12 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg12->AddEntry(fHistAway_[5],"Away-side Default","pl");
    leg12->AddEntry(fHistAway[9],"Away-side TPCPIDTight","pl");
    leg12->AddEntry(fHistAway[10],"Away-side TPCPIDLoose","pl");
    leg12->Draw("same");
    can12->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/Away_TPCPIDTight_TPCPIDLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

/////For K0Loose and K0Tight
    TCanvas *can13 = Plotter::CreateCanvas("c13");
    fHistUE_[0] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[0]->SetMarkerStyle(20);
    fHistUE[1]->SetMarkerStyle(20);
    fHistUE_[0]->SetMarkerColor(kRed);
    fHistUE_[0]->SetLineColor(kRed);
    fHistUE[1]->SetMarkerColor(kBlack);
    fHistUE[1]->SetLineColor(kBlack);
    fHistUE[2]->SetMarkerStyle(20);
    fHistUE[2]->SetMarkerColor(kBlue);
    fHistUE[2]->SetLineColor(kBlue);
    
    fHistUE[1]->Divide(fHistUE[0]);
    fHistUE[2]->Divide(fHistUE[0]);
    fHistUE_[0]->Divide(fHistUE[0]);
    fHistUE_[0]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[0]->DrawCopy("");
    fHistUE[2]->DrawCopy("p same");
    fHistUE[1]->DrawCopy("p same");
    TPaveText *pave13 = new TPaveText();
    Plotter::SetPaveText(pave13,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave13->AddText("pp, 13.6 TeV");
    pave13->AddText(Form("h-%s",finalNames[part].Data()));
    pave13->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave13->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave13->AddText("|#Delta#eta| < 1.0");
    pave13->Draw("same");
    TLegend *leg13 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg13->AddEntry(fHistUE_[0],"UE Default","pl");
    leg13->AddEntry(fHistUE[1],"UE K0Loose","pl");
    leg13->AddEntry(fHistUE[2],"UE K0Tight","pl");
    leg13->Draw("same");
    can13->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_K0Loose_K0Tight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For MassTight and MassLoose
    TCanvas *can14 = Plotter::CreateCanvas("c14");
    fHistUE_[1] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[1]->SetMarkerStyle(20);
    fHistUE[3]->SetMarkerStyle(20);
    fHistUE[4]->SetMarkerStyle(20);
    fHistUE_[1]->SetMarkerColor(kRed);
    fHistUE_[1]->SetLineColor(kRed);
    fHistUE[3]->SetMarkerColor(kBlack);
    fHistUE[3]->SetLineColor(kBlack);
    fHistUE[4]->SetMarkerColor(kBlue);
    fHistUE[4]->SetLineColor(kBlue);
    
    fHistUE[3]->Divide(fHistUE[0]);
    fHistUE[4]->Divide(fHistUE[0]);
    fHistUE_[1]->Divide(fHistUE[0]);
    fHistUE_[1]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[1]->DrawCopy("");
    fHistUE[3]->DrawCopy("p same");
    fHistUE[4]->DrawCopy("p same");
    TPaveText *pave14 = new TPaveText();
    Plotter::SetPaveText(pave14,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave14->AddText("pp, 13.6 TeV");
    pave14->AddText(Form("h-%s",finalNames[part].Data()));
    pave14->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave14->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave14->AddText("|#Delta#eta| < 1.0");
    pave14->Draw("same");
    TLegend *leg14 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg14->AddEntry(fHistUE_[1],"UE Default","pl");
    leg14->AddEntry(fHistUE[3],"UE MassTight","pl");
    leg14->AddEntry(fHistUE[4],"UE MassLoose","pl");
    leg14->Draw("same");
    can14->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_MassTight_MassLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For PVAcceptanceTight
    TCanvas *can15 = Plotter::CreateCanvas("c15");
    fHistUE_[2] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[2]->SetMarkerStyle(20);
    fHistUE[5]->SetMarkerStyle(20);
    fHistUE_[2]->SetMarkerColor(kRed);
    fHistUE_[2]->SetLineColor(kRed);
    fHistUE[5]->SetMarkerColor(kBlack);
    fHistUE[5]->SetLineColor(kBlack);
    
    fHistUE[5]->Divide(fHistUE[0]);
    fHistUE_[2]->Divide(fHistUE[0]);
    fHistUE_[2]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[2]->DrawCopy("");
    fHistUE[5]->DrawCopy("p same");
    TPaveText *pave15 = new TPaveText();
    Plotter::SetPaveText(pave15,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave15->AddText("pp, 13.6 TeV");
    pave15->AddText(Form("h-%s",finalNames[part].Data()));
    pave15->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave15->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave15->AddText("|#Delta#eta| < 1.0");
    pave15->Draw("same");
    TLegend *leg15 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg15->AddEntry(fHistUE_[2],"UE Default","pl");
    leg15->AddEntry(fHistUE[5],"UE PVAcceptanceTight","pl");
    leg15->Draw("same");
    can15->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_PVAcceptanceTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCcrossedRowsTriggerTight and TPCcrossedRowsAssociatedTight
    TCanvas *can16 = Plotter::CreateCanvas("c16");
    fHistUE_[3] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[3]->SetMarkerStyle(20);
    fHistUE[6]->SetMarkerStyle(20);
    fHistUE[7]->SetMarkerStyle(20);
    fHistUE_[3]->SetMarkerColor(kRed);
    fHistUE_[3]->SetLineColor(kRed);
    fHistUE[6]->SetMarkerColor(kBlack);
    fHistUE[6]->SetLineColor(kBlack);
    fHistUE[7]->SetMarkerColor(kBlue);
    fHistUE[7]->SetLineColor(kBlue);
    
    fHistUE[6]->Divide(fHistUE[0]);
    fHistUE[7]->Divide(fHistUE[0]);
    fHistUE_[3]->Divide(fHistUE[0]);
    fHistUE_[3]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[3]->DrawCopy("");
    fHistUE[6]->DrawCopy("p same");
    fHistUE[7]->DrawCopy("p same");
    TPaveText *pave16 = new TPaveText();
    Plotter::SetPaveText(pave16,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave16->AddText("pp, 13.6 TeV");
    pave16->AddText(Form("h-%s",finalNames[part].Data()));
    pave16->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave16->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave16->AddText("|#Delta#eta| < 1.0");
    pave16->Draw("same");
    TLegend *leg16 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg16->AddEntry(fHistUE_[3],"UE Default","pl");
    leg16->AddEntry(fHistUE[6],"UE TPCcrossedRowsTriggerTight","pl");
    leg16->AddEntry(fHistUE[7],"UE TPCcrossedRowsAssociatedTight","pl");
    leg16->Draw("same");
    can16->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_TPCcrossedRowsTriggerTight_TPCcrossedRowsAssociatedTight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TriggDCATight
    TCanvas *can17 = Plotter::CreateCanvas("c17");
    fHistUE_[4] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[4]->SetMarkerStyle(20);
    fHistUE[8]->SetMarkerStyle(20);
    fHistUE_[4]->SetMarkerColor(kRed);
    fHistUE_[4]->SetLineColor(kRed);
    fHistUE[8]->SetMarkerColor(kBlack);
    fHistUE[8]->SetLineColor(kBlack);
    
    fHistUE[8]->Divide(fHistUE[0]);
    fHistUE_[4]->Divide(fHistUE[0]);
    fHistUE_[4]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[4]->DrawCopy("");
    fHistUE[8]->DrawCopy("p same");
    TPaveText *pave17 = new TPaveText();
    Plotter::SetPaveText(pave17,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave17->AddText("pp, 13.6 TeV");
    pave17->AddText(Form("h-%s",finalNames[part].Data()));
    pave17->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave17->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave17->AddText("|#Delta#eta| < 1.0");
    pave17->Draw("same");
    TLegend *leg17 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg17->AddEntry(fHistUE_[4],"UE Default","pl");
    leg17->AddEntry(fHistUE[8],"UE TriggDCATight","pl");
    leg17->Draw("same");
    can17->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_TriggDCATight_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

//////For TPCPIDTight and TPCPIDLoose
    TCanvas *can18 = Plotter::CreateCanvas("c18");
    fHistUE_[5] = (TH1D *)fHistUE[0]->Clone();
    fHistUE_[5]->SetMarkerStyle(20);
    fHistUE[9]->SetMarkerStyle(20);
    fHistUE[10]->SetMarkerStyle(20);
    fHistUE_[5]->SetMarkerColor(kRed);
    fHistUE_[5]->SetLineColor(kRed);
    fHistUE[9]->SetMarkerColor(kBlack);
    fHistUE[9]->SetLineColor(kBlack);
    fHistUE[10]->SetMarkerColor(kBlue);
    fHistUE[10]->SetLineColor(kBlue);
    
    fHistUE[10]->Divide(fHistUE[0]);
    fHistUE[9]->Divide(fHistUE[0]);
    fHistUE_[5]->Divide(fHistUE[0]);
    fHistUE_[5]->GetYaxis()->SetRangeUser(0.85,1.15);
    fHistUE_[5]->DrawCopy("");
    fHistUE[9]->DrawCopy("p same");
    fHistUE[10]->DrawCopy("p same");
    TPaveText *pave18 = new TPaveText();
    Plotter::SetPaveText(pave18,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave18->AddText("pp, 13.6 TeV");
    pave18->AddText(Form("h-%s",finalNames[part].Data()));
    pave18->AddText(Form("Multiplicity: %s",multiplicityPave[multClass].Data()));
    pave18->AddText(Form("#font[18]{p}^{trigg}_{T}:%s GeV/#font[18]{c}",ptTriggerBinRange[ptTriggBin].Data()));
    pave18->AddText("|#Delta#eta| < 1.0");
    pave18->Draw("same");
    TLegend *leg18 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg18->AddEntry(fHistUE_[5],"UE Default","pl");
    leg18->AddEntry(fHistUE[9],"UE TPCPIDTight","pl");
    leg18->AddEntry(fHistUE[10],"Away TPCPIDLoose","pl");
    leg18->Draw("same");
    can18->SaveAs(Form("../Plots/Yields/K0s/CompareRatio/UE_TPCPIDTight_TPCPIDLoose_%s_%s.pdf",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));


can1->Write(Form("Near_K0Loose/K0Tight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can2->Write(Form("Near_MassTight/MassLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can3->Write(Form("Near_PVAcceptanceTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can4->Write(Form("Near_TPCcrossedRowsTriggerTight/TPCcrossedRowsAssociatedTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can5->Write(Form("Near_TriggDCATight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can6->Write(Form("Near_TPCPIDTight/TPCPIDLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can7->Write(Form("Away_K0Loose/K0Tight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can8->Write(Form("Away_MassTight/MassLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can9->Write(Form("Away_PVAcceptanceTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can10->Write(Form("Away_TPCcrossedRowsTriggerTight/TPCcrossedRowsAssociatedTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can11->Write(Form("Away_TriggDCATight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can12->Write(Form("Away_TPCPIDTight/TPCPIDLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can13->Write(Form("UE_K0Loose/K0Tight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can14->Write(Form("UE_MassTight/MassLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can15->Write(Form("UE_PVAcceptanceTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can16->Write(Form("UE_TPCcrossedRowsTriggerTight/TPCcrossedRowsAssociatedTight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can17->Write(Form("UE_TriggDCATight_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));
can18->Write(Form("UE_TPCPIDTight/TPCPIDLoose_%s_%s",multiplicityNames[multClass].Data(),ptTriggerBinRange[ptTriggBin].Data()));

  fFileNew->Close();
}
