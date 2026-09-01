#include "Plotter.h"

TH1F * GetBachgroundHist(TH1F* hist);
TH1F * GetBachgroundHisteta(TH1F* hist);
TH2F * GetBachgroundHist2F(TH1F* hist,TH2F* hist2f);

void CompareYieldsapass6( Int_t part=1 ){

  TString particle[8]={"Pion","K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus"};
  TString finalNames[]={"Pion","K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})"};
  TString nameSave[]={"Pion","K0s","Lam","Xi","Omega"};
  TString multBinRange[] = {"0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString ptBinRange[9] = {"0-1","1-2","2-3","3-4","4-6","6-8","8-10","10-12","12-15"};
  TString ptTriggerBinRange[4] = {"2-4","4-6","6-10","10-50"};
  TFile *file[4];
  TFile *file1[4];

  //TFile * fFile = TFile::Open(Form("~/Desktop/1/Yields_%s_Mult_1.root",nameSave[part].Data()));
  file[0] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 0));
  file[1] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 1));
  file[2] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 2));
  file[3] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 3));
  file1[0] = new TFile(Form("../data/Yields/K0s/apass6/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 0));
  file1[1] = new TFile(Form("../data/Yields/K0s/apass6/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 1));
  file1[2] = new TFile(Form("../data/Yields/K0s/apass6/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 2));
  file1[3] = new TFile(Form("../data/Yields/K0s/apass6/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 3));

  const Int_t nPtBins = 9;
  const Int_t nPtTriggerBins = 4;
  Double_t ptBins[nPtBins+1]={0.,1.,2.,3.,4.,6.,8.,10.,12.,15.};
  Double_t ptTriggBins[]={2.,4.,6.,10.,100};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};


  TH1D * fHistNear[nPtTriggerBins];
  TH1D * fHistAway[nPtTriggerBins];
  TH1D * fHistUE[nPtTriggerBins];
  TH1D * fHistNear1[nPtTriggerBins];
  TH1D * fHistAway1[nPtTriggerBins];
  TH1D * fHistUE1[nPtTriggerBins];


  //TFile * fFileNew = TFile::Open (Form("~/Desktop/1/Compare%s.root",nameSave[part].Data()),"RECREATE");
  for(Int_t iPtTrigger = 0; iPtTrigger < nPtTriggerBins; iPtTrigger++){

    fHistNear[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistNear"));
    fHistAway[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistAway"));
    fHistUE[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistUE"));
    fHistNear1[iPtTrigger] = (TH1D*) file1[iPtTrigger]->Get(Form("fHistNear"));
    fHistAway1[iPtTrigger] = (TH1D*) file1[iPtTrigger]->Get(Form("fHistAway"));
    fHistUE1[iPtTrigger] = (TH1D*) file1[iPtTrigger]->Get(Form("fHistUE"));
  }
  /*
    TCanvas *can1 = Plotter::CreateCanvas("c1");
    gStyle->SetErrorX(0.01);
    can1->GetPadSave()->SetLogy();
    fHistNear[0]->GetYaxis()->SetRangeUser(0.3*fHistUE[0]->GetMinimum(),1.8*fHistNear1[0]->GetMaximum());
    fHistNear[0]->Draw();
    fHistNear1[0]->SetMarkerColor(7);
    fHistNear1[0]->Draw("same");
    fHistAway[0]->Draw("same");
    fHistAway1[0]->SetMarkerColor(6);
    fHistAway1[0]->Draw("same");
    fHistUE[0]->Draw("same");
    fHistUE1[0]->SetMarkerColor(1);
    fHistUE1[0]->Draw("same");
    
    TPaveText *pave1 = new TPaveText();
    Plotter::SetPaveText(pave1,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave1->AddText("pp, 13.6 TeV");
    pave1->AddText(Form("h-%s",finalNames[part].Data()));
    pave1->AddText("Multiplicity: MB");
    pave1->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[0].Data()));
    pave1->AddText("|#Delta#eta| < 1.0");
    pave1->Draw("same");
    TLegend *leg1 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.04);
    leg1->AddEntry(fHistNear[0],"Near-side apass4","pl");
    leg1->AddEntry(fHistNear1[0],"Near-side apass6","pl");
    leg1->AddEntry(fHistAway[0],"Away-side apass4","pl");
    leg1->AddEntry(fHistAway1[0],"Away-side apass6","pl");
    leg1->AddEntry(fHistUE[0],"UE apass4","pl");
    leg1->AddEntry(fHistUE1[0],"UE apass6","pl");

    leg1->Draw("same");
    can1->SaveAs(Form("~/Desktop/pttrigger0.pdf"));
    */
/*
    TCanvas *can2 = Plotter::CreateCanvas("c2");
    gStyle->SetErrorX(0.01);
    can2->GetPadSave()->SetLogy();
    fHistNear[1]->GetYaxis()->SetRangeUser(0.3*fHistUE[1]->GetMinimum(),1.8*fHistNear1[1]->GetMaximum());
    fHistNear[1]->Draw();
    fHistNear1[1]->SetMarkerColor(7);
    fHistNear1[1]->Draw("same");
    fHistAway[1]->Draw("same");
    fHistAway1[1]->SetMarkerColor(6);
    fHistAway1[1]->Draw("same");
    fHistUE[1]->Draw("same");
    fHistUE1[1]->SetMarkerColor(7);
    fHistUE1[1]->Draw("same");
    
    TPaveText *pave2 = new TPaveText();
    Plotter::SetPaveText(pave2,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave2->AddText("pp, 13.6 TeV");
    pave2->AddText(Form("h-%s",finalNames[part].Data()));
    pave2->AddText("Multiplicity: MB");
    pave2->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[1].Data()));
    pave2->AddText("|#Delta#eta| < 1.0");
    pave2->Draw("same");
    TLegend *leg2 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.04);
    leg2->AddEntry(fHistNear[1],"Near-side apass4","pl");
    leg2->AddEntry(fHistNear1[1],"Near-side apass6","pl");
    leg2->AddEntry(fHistAway[1],"Away-side apass4","pl");
    leg2->AddEntry(fHistAway1[1],"Away-side apass6","pl");
    leg2->AddEntry(fHistUE[1],"UE apass4","pl");
    leg2->AddEntry(fHistUE1[1],"UE apass6","pl");

    leg2->Draw("same");
    can2->SaveAs(Form("~/Desktop/pttrigger1.pdf"));
*/
///*
    TCanvas *can3 = Plotter::CreateCanvas("c3");
    //fHistNear[0]->GetYaxis()->SetRangeUser(0.3*fHistUE[0]->GetMinimum(),1.8*fHistNear1[0]->GetMaximum());
    fHistNear[0]->Divide(fHistNear1[0]);
    fHistAway[0]->Divide(fHistAway1[0]);
    fHistUE[0]->Divide(fHistUE1[0]);
    fHistNear[0]->GetYaxis()->SetRangeUser(0.5*fHistAway[0]->GetMinimum(),1.5*fHistAway[0]->GetMaximum());
    fHistNear[0]->Draw();
    fHistAway[0]->Draw("same");
    fHistUE[0]->Draw("same");
    
    TPaveText *pave3 = new TPaveText();
    Plotter::SetPaveText(pave3,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave3->AddText("pp, 13.6 TeV");
    pave3->AddText(Form("h-%s",finalNames[part].Data()));
    pave3->AddText("Multiplicity: MB");
    pave3->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[0].Data()));
    pave3->AddText("|#Delta#eta| < 1.0");
    pave3->Draw("same");
    TLegend *leg3 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.04);
    leg3->AddEntry(fHistNear[0],"Near-side apass4/apass6","pl");
    leg3->AddEntry(fHistAway[0],"Away-side apass4/apass6","pl");
    leg3->AddEntry(fHistUE[0],"UE apass4/apass6","pl");

    leg3->Draw("same");
    can3->SaveAs(Form("~/Desktop/pttrigger0_Divide.pdf"));
   //*/
    TCanvas *can4 = Plotter::CreateCanvas("c4");
    //fHistNear[0]->GetYaxis()->SetRangeUser(0.3*fHistUE[0]->GetMinimum(),1.8*fHistNear1[0]->GetMaximum());
    fHistNear[1]->Divide(fHistNear1[1]);
    fHistAway[1]->Divide(fHistAway1[1]);
    fHistUE[1]->Divide(fHistUE1[1]);
    fHistNear[1]->GetYaxis()->SetRangeUser(0.5*fHistAway[1]->GetMinimum(),1.5*fHistAway[1]->GetMaximum());
    fHistNear[1]->Draw();
    fHistAway[1]->Draw("same");
    fHistUE[1]->Draw("same");
    
    TPaveText *pave4 = new TPaveText();
    Plotter::SetPaveText(pave4,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave4->AddText("pp, 13.6 TeV");
    pave4->AddText(Form("h-%s",finalNames[part].Data()));
    pave4->AddText("Multiplicity: MB");
    pave4->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[1].Data()));
    pave4->AddText("|#Delta#eta| < 1.0");
    pave4->Draw("same");
    TLegend *leg4 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.04);
    leg4->AddEntry(fHistNear[1],"Near-side apass4/apass6","pl");
    leg4->AddEntry(fHistAway[1],"Away-side apass4/apass6","pl");
    leg4->AddEntry(fHistUE[1],"UE apass4/apass6","pl");

    leg4->Draw("same");
    can4->SaveAs(Form("~/Desktop/pttrigger1_Divide.pdf"));
}

//____________________________________________________________________
TH1F * GetBachgroundHist(TH1F* hist){

  //Int_t bins[8]={43,44,45,46,76,77,78,79};
  Double_t value =0;
  Double_t err=0;
  Double_t mininum=0;

  for (size_t i = 0; i < 4; i++) {
    mininum = hist->GetMinimum(mininum);
    value+=mininum;
    err+=TMath::Power(hist->GetBinError(hist->FindBin(mininum)),2);
  }
  err=TMath::Sqrt(err);
  value=value/4;
  err=err/4;

  TH1F* bckg = (TH1F*) hist->Clone();
  for (size_t iPhi = 1; iPhi < hist->GetXaxis()->GetNbins()+1; iPhi++) {
    bckg->SetBinContent(iPhi,value);
    bckg->SetBinError(iPhi,err);
  }
  return bckg;

}
TH1F * GetBachgroundHisteta(TH1F* hist){

  Int_t bins[8]={1,2,3,4,5,6,7,8};
  Double_t value =0;
  Double_t err=0;

  for (size_t i = 0; i < 8; i++) {
    value+=hist->GetBinContent(bins[i]);
    err+=TMath::Power(hist->GetBinError(bins[i]),2);
  }
  err=TMath::Sqrt(err);
  value=value/8;
  err=err/8;

  TH1F* bckg = (TH1F*) hist->Clone();
  for (size_t iPhi = 1; iPhi < hist->GetXaxis()->GetNbins()+1; iPhi++) {
    bckg->SetBinContent(iPhi,value);
    bckg->SetBinError(iPhi,err);
  }
  return bckg;

}
TH2F * GetBachgroundHist2F(TH1F* hist,TH2F* hist2f){

  Int_t bins[8]={43,44,45,46,76,77,78,79};
  Double_t value =0;
  Double_t err=0;

  for (size_t i = 0; i < 8; i++) {
    value+=hist->GetBinContent(bins[i]);
    err+=TMath::Power(hist->GetBinError(bins[i]),2);
  }
  err=TMath::Sqrt(err);
  value=value/8;
  err=err/8;

  TH2F* bckg = (TH2F*) hist2f->Clone();
  for (size_t iPhi = 1; iPhi < hist2f->GetXaxis()->GetNbins()+1; iPhi++) {
      for (size_t iEta = 1; iEta < hist2f->GetXaxis()->GetNbins()+1; iEta++) {
            bckg->SetBinContent(iPhi,iEta,value);
            bckg->SetBinError(iPhi,iEta,err);
      }
  }
  return bckg;

}