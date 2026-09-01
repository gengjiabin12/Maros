#include "Plotter.h"

TH1F * GetBachgroundHist(TH1F* hist);
TH1F * GetBachgroundHisteta(TH1F* hist);
TH2F * GetBachgroundHist2F(TH1F* hist,TH2F* hist2f);

void CompareYieldsTri( Int_t part=1 ){

  TString particle[8]={"Pion","K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus"};
  TString finalNames[]={"Pion","K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})"};
  TString nameSave[]={"Pion","K0s","Lam","Xi","Omega"};
  TString multBinRange[] = {"0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString ptBinRange[9] = {"0-1","1-2","2-3","3-4","4-6","6-8","8-10","10-12","12-15"};
  TString ptTriggerBinRange[4] = {"2-4","4-6","6-10","10-50"};
  TFile *file[4];

  //TFile * fFile = TFile::Open(Form("~/Desktop/1/Yields_%s_Mult_1.root",nameSave[part].Data()));
file[0] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 0));
file[1] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 1));
file[2] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 2));
file[3] = new TFile(Form("../data/Yields/K0s/Default/Yields_K0s_MB_fullrangePeak_11_flat_ptTrigg%d.root", 3));
TFile * fFilesyst = new TFile(Form("../data/Yields/%s/WholeUncer/Uncertainty.root",nameSave[part].Data()));

  const Int_t nPtBins = 9;
  const Int_t nPtTriggerBins = 4;
  Double_t ptBins[nPtBins+1]={0.,1.,2.,3.,4.,6.,8.,10.,12.,15.};
  Double_t ptTriggBins[]={2.,4.,6.,10.,100};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
  TH1F * fHistGenWithBg[nPtBins][nPtTriggerBins];
  TH1F * fHistRecWithBg[nPtBins][nPtTriggerBins];
  TH1F * fHistGenWithoutBg[nPtBins][nPtTriggerBins];
  TH1F * fHistRecWithoutBg[nPtBins][nPtTriggerBins];

  TH1D * fHistNear[nPtTriggerBins];
  TH1D * fHistAway[nPtTriggerBins];
  TH1D * fHistUE[nPtTriggerBins];
  TH1D * fHistNear1[nPtTriggerBins];
  TH1D * fHistAway1[nPtTriggerBins];
  TH1D * fHistUE1[nPtTriggerBins];
  TH1F * fProjsystNear[4];
  TH1F * fProjsystAway[4];
  TH1F * fProjsystUE[4];
  fProjsystNear[0] = (TH1F *)fFilesyst->Get(Form("fhistsyst_Near_MB_pttrigger%d",0));
  fProjsystAway[0] =  (TH1F *)fFilesyst->Get(Form("fhistsyst_Away_MB_pttrigger%d",0));
  fProjsystUE[0] =(TH1F *)fFilesyst->Get(Form("fhistsyst_UE_MB_pttrigger%d",0));
  fProjsystNear[1] = (TH1F *)fFilesyst->Get(Form("fhistsyst_Near_MB_pttrigger%d",1));
  fProjsystAway[1] =  (TH1F *)fFilesyst->Get(Form("fhistsyst_Away_MB_pttrigger%d",1));
  fProjsystUE[1] =(TH1F *)fFilesyst->Get(Form("fhistsyst_UE_MB_pttrigger%d",1));
  fProjsystNear[2] = (TH1F *)fFilesyst->Get(Form("fhistsyst_Near_MB_pttrigger%d",2));
  fProjsystAway[2] =  (TH1F *)fFilesyst->Get(Form("fhistsyst_Away_MB_pttrigger%d",2));
  fProjsystUE[2] =(TH1F *)fFilesyst->Get(Form("fhistsyst_UE_MB_pttrigger%d",2));
  fProjsystNear[3] = (TH1F *)fFilesyst->Get(Form("fhistsyst_Near_MB_pttrigger%d",3));
  fProjsystAway[3] =  (TH1F *)fFilesyst->Get(Form("fhistsyst_Away_MB_pttrigger%d",3));
  fProjsystUE[3] =(TH1F *)fFilesyst->Get(Form("fhistsyst_UE_MB_pttrigger%d",3));
  //TFile * fFileNew = TFile::Open (Form("~/Desktop/1/Compare%s.root",nameSave[part].Data()),"RECREATE");
  for(Int_t iPtTrigger = 0; iPtTrigger < nPtTriggerBins; iPtTrigger++){

    fHistNear[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistNear"));
    fHistAway[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistAway"));
    fHistUE[iPtTrigger] = (TH1D*) file[iPtTrigger]->Get(Form("fHistUE"));
    fHistNear1[iPtTrigger] = new TH1D(Form("fHistNear%d",iPtTrigger),"",nPtBins,ptBins);
    fHistAway1[iPtTrigger] = new TH1D(Form("fHistAway%d",iPtTrigger),"",nPtBins,ptBins);
    fHistUE1[iPtTrigger] = new TH1D(Form("fHistUE%d",iPtTrigger),"",nPtBins,ptBins);
  }
    TCanvas *can1 = Plotter::CreateCanvas("c1");
    gStyle->SetErrorX(0.01);
    can1->GetPadSave()->SetLogy();
    fHistNear[0]->SetMarkerStyle(20);
    fHistNear[1]->SetMarkerStyle(20);
    fHistNear[0]->SetMarkerColor(kRed);
    fHistNear[0]->SetLineColor(kRed);
    fHistNear[1]->SetMarkerColor(kBlack);
    fHistNear[1]->SetLineColor(kBlack);
    fHistNear[2]->SetMarkerStyle(20);
    fHistNear[2]->SetMarkerColor(kBlue);
    fHistNear[2]->SetLineColor(kBlue);
    fHistNear[3]->SetMarkerStyle(20);
    fHistNear[3]->SetMarkerColor(kGreen);
    fHistNear[3]->SetLineColor(kGreen);
    
    for(Int_t iPt=0; iPt<nPtBins; iPt++){
    fHistNear1[0]->SetBinContent(iPt+1,fHistNear[0]->GetBinContent(iPt+1));
    fHistNear1[1]->SetBinContent(iPt+1,fHistNear[1]->GetBinContent(iPt+1));
    fHistNear1[2]->SetBinContent(iPt+1,fHistNear[2]->GetBinContent(iPt+1));
    fHistNear1[3]->SetBinContent(iPt+1,fHistNear[3]->GetBinContent(iPt+1));
    fHistAway1[0]->SetBinContent(iPt+1,fHistAway[0]->GetBinContent(iPt+1));
    fHistAway1[1]->SetBinContent(iPt+1,fHistAway[1]->GetBinContent(iPt+1));
    fHistAway1[2]->SetBinContent(iPt+1,fHistAway[2]->GetBinContent(iPt+1));
    fHistAway1[3]->SetBinContent(iPt+1,fHistAway[3]->GetBinContent(iPt+1));
    fHistUE1[0]->SetBinContent(iPt+1,fHistUE[0]->GetBinContent(iPt+1));
    fHistUE1[1]->SetBinContent(iPt+1,fHistUE[1]->GetBinContent(iPt+1));
    fHistUE1[2]->SetBinContent(iPt+1,fHistUE[2]->GetBinContent(iPt+1));
    fHistUE1[3]->SetBinContent(iPt+1,fHistUE[3]->GetBinContent(iPt+1));
    fHistNear1[0]->SetBinError(iPt+1,fHistNear[0]->GetBinContent(iPt+1)*fProjsystNear[0]->GetBinContent(iPt+1));
    fHistNear1[1]->SetBinError(iPt+1,fHistNear[1]->GetBinContent(iPt+1)*fProjsystNear[1]->GetBinContent(iPt+1));
    fHistNear1[2]->SetBinError(iPt+1,fHistNear[2]->GetBinContent(iPt+1)*fProjsystNear[2]->GetBinContent(iPt+1));
    fHistNear1[3]->SetBinError(iPt+1,fHistNear[3]->GetBinContent(iPt+1)*fProjsystNear[3]->GetBinContent(iPt+1));
    fHistAway1[0]->SetBinError(iPt+1,fHistAway[0]->GetBinContent(iPt+1)*fProjsystAway[0]->GetBinContent(iPt+1));
    fHistAway1[1]->SetBinError(iPt+1,fHistAway[1]->GetBinContent(iPt+1)*fProjsystAway[1]->GetBinContent(iPt+1));
    fHistAway1[2]->SetBinError(iPt+1,fHistAway[2]->GetBinContent(iPt+1)*fProjsystAway[2]->GetBinContent(iPt+1));
    fHistAway1[3]->SetBinError(iPt+1,fHistAway[3]->GetBinContent(iPt+1)*fProjsystAway[3]->GetBinContent(iPt+1));
    fHistUE1[0]->SetBinError(iPt+1,fHistUE[0]->GetBinContent(iPt+1)*fProjsystUE[0]->GetBinContent(iPt+1));
    fHistUE1[1]->SetBinError(iPt+1,fHistUE[1]->GetBinContent(iPt+1)*fProjsystUE[1]->GetBinContent(iPt+1));
    fHistUE1[2]->SetBinError(iPt+1,fHistUE[2]->GetBinContent(iPt+1)*fProjsystUE[2]->GetBinContent(iPt+1));
    fHistUE1[3]->SetBinError(iPt+1,fHistUE[3]->GetBinContent(iPt+1)*fProjsystUE[3]->GetBinContent(iPt+1));
  }
  
    fHistNear[3]->DrawCopy("ex0");
    fHistNear[1]->DrawCopy("same ex0");
    fHistNear[2]->DrawCopy("same ex0");
    fHistNear[0]->DrawCopy("same ex0");
    
    fHistNear1[3]->SetFillStyle(0);
    fHistNear1[0]->SetFillStyle(0);
    fHistNear1[1]->SetFillStyle(0);
    fHistNear1[2]->SetFillStyle(0);
    fHistNear1[3]->DrawCopy("same e2");
    fHistNear1[1]->DrawCopy("same e2");
    fHistNear1[2]->DrawCopy("same e2");
    fHistNear1[0]->DrawCopy("same e2");
    
    TPaveText *pave1 = new TPaveText();
    Plotter::SetPaveText(pave1,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave1->AddText("pp, 13.6 TeV");
    pave1->AddText(Form("h-%s",finalNames[part].Data()));
    pave1->AddText("Multiplicity: 0-1%");
    //pave1->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[iPtTrigger].Data()));
    pave1->AddText("|#Delta#eta| < 1.0");
    pave1->Draw("same");
    TLegend *leg1 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg1->AddEntry(fHistNear[0],"Near-side #font[12]{p}^{trigg}_{T}:2-4 GeV/#font[12]{c}","pl");
    leg1->AddEntry(fHistNear[1],"Near-side #font[12]{p}^{trigg}_{T}:4-6 GeV/#font[12]{c}","pl");
    leg1->AddEntry(fHistNear[2],"Near-side #font[12]{p}^{trigg}_{T}:6-10 GeV/#font[12]{c}","pl");
    leg1->AddEntry(fHistNear[3],"Near-side #font[12]{p}^{trigg}_{T}:10-50 GeV/#font[12]{c}","pl");
    leg1->Draw("same");
    can1->SaveAs(Form("~/Desktop/NearSide.png"));
    //can1->SaveAs(Form("~/Desktop/EffCorrected/Plots/CloureTest/Yields/%s/NearSide_ptTrigger%s.pdf",nameSave[part].Data(),ptTriggerBinRange[iPtTrigger].Data()));
    
    TCanvas *can2 = Plotter::CreateCanvas("c2");
    gStyle->SetErrorX(0.01);
    can2->GetPadSave()->SetLogy();
    fHistAway[0]->SetMarkerStyle(20);
    fHistAway[1]->SetMarkerStyle(20);
    fHistAway[0]->SetMarkerColor(kRed);
    fHistAway[0]->SetLineColor(kRed);
    fHistAway[1]->SetMarkerColor(kBlack);
    fHistAway[1]->SetLineColor(kBlack);
    fHistAway[2]->SetMarkerStyle(20);
    fHistAway[2]->SetMarkerColor(kBlue);
    fHistAway[2]->SetLineColor(kBlue);
    fHistAway[3]->SetMarkerStyle(20);
    fHistAway[3]->SetMarkerColor(kGreen);
    fHistAway[3]->SetLineColor(kGreen);
    fHistAway[0]->GetYaxis()->SetRangeUser(0.5*fHistAway[0]->GetMinimum(),1.5*fHistAway[3]->GetMaximum());
    fHistAway[0]->DrawCopy("ex0");
    fHistAway[1]->DrawCopy("ex0 same");
    fHistAway[2]->DrawCopy("ex0 same");
    fHistAway[3]->DrawCopy("ex0 same");
    fHistAway1[3]->SetFillStyle(0);
    fHistAway1[0]->SetFillStyle(0);
    fHistAway1[1]->SetFillStyle(0);
    fHistAway1[2]->SetFillStyle(0);
    fHistAway1[3]->DrawCopy("same e2");
    fHistAway1[1]->DrawCopy("same e2");
    fHistAway1[2]->DrawCopy("same e2");
    fHistAway1[0]->DrawCopy("same e2");
    TPaveText *pave2 = new TPaveText();
    Plotter::SetPaveText(pave2,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave2->AddText("pp, 13.6 TeV");
    pave2->AddText(Form("h-%s",finalNames[part].Data()));
    pave2->AddText("Multiplicity: 0-1%");
    //pave1->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[iPtTrigger].Data()));
    pave2->AddText("|#Delta#eta| < 1.0");
    pave2->Draw("same");
    TLegend *leg2 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg2->AddEntry(fHistAway[0],"Away-side #font[12]{p}^{trigg}_{T}:2-4 GeV/#font[12]{c}","pl");
    leg2->AddEntry(fHistAway[1],"Away-side #font[12]{p}^{trigg}_{T}:4-6 GeV/#font[12]{c}","pl");
    leg2->AddEntry(fHistAway[2],"Away-side #font[12]{p}^{trigg}_{T}:6-10 GeV/#font[12]{c}","pl");
    leg2->AddEntry(fHistAway[3],"Away-side #font[12]{p}^{trigg}_{T}:10-50 GeV/#font[12]{c}","pl");
    leg2->Draw("same");
    can2->SaveAs(Form("~/Desktop/AwaySide.png"));

    TCanvas *can3 = Plotter::CreateCanvas("c3");
    gStyle->SetErrorX(0.01);
    can3->GetPadSave()->SetLogy();
    fHistUE[0]->SetMarkerStyle(20);
    fHistUE[1]->SetMarkerStyle(20);
    fHistUE[0]->SetMarkerColor(kRed);
    fHistUE[0]->SetLineColor(kRed);
    fHistUE[1]->SetMarkerColor(kBlack);
    fHistUE[1]->SetLineColor(kBlack);
    fHistUE[2]->SetMarkerStyle(20);
    fHistUE[2]->SetMarkerColor(kBlue);
    fHistUE[2]->SetLineColor(kBlue);
    fHistUE[3]->SetMarkerStyle(20);
    fHistUE[3]->SetMarkerColor(kGreen);
    fHistUE[3]->SetLineColor(kGreen);
    
    fHistUE[0]->DrawCopy("ex0");
    fHistUE[1]->DrawCopy("ex0 same");
    fHistUE[2]->DrawCopy("ex0 same");
    fHistUE[3]->DrawCopy("ex0 same");
    fHistUE1[3]->SetFillStyle(0);
    fHistUE1[0]->SetFillStyle(0);
    fHistUE1[1]->SetFillStyle(0);
    fHistUE1[2]->SetFillStyle(0);
    fHistUE1[3]->DrawCopy("same e2");
    fHistUE1[1]->DrawCopy("same e2");
    fHistUE1[2]->DrawCopy("same e2");
    fHistUE1[0]->DrawCopy("same e2");
    TPaveText *pave3 = new TPaveText();
    Plotter::SetPaveText(pave3,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
    pave3->AddText("pp, 13.6 TeV");
    pave3->AddText(Form("h-%s",finalNames[part].Data()));
    pave3->AddText("Multiplicity: 0-1%");
    //pave1->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[iPtTrigger].Data()));
    pave3->AddText("|#Delta#eta| < 1.0");
    pave3->Draw("same");
    TLegend *leg3 = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);
    leg3->AddEntry(fHistUE[0],"UE #font[12]{p}^{trigg}_{T}:2-4 GeV/#font[12]{c}","pl");
    leg3->AddEntry(fHistUE[1],"UE #font[12]{p}^{trigg}_{T}:4-6 GeV/#font[12]{c}","pl");
    leg3->AddEntry(fHistUE[2],"UE #font[12]{p}^{trigg}_{T}:6-10 GeV/#font[12]{c}","pl");
    leg3->AddEntry(fHistUE[3],"UE #font[12]{p}^{trigg}_{T}:10-50 GeV/#font[12]{c}","pl");
    leg3->Draw("same");
    can3->SaveAs(Form("~/Desktop/UE.png"));
    //can3->SaveAs(Form("~/Desktop/EffCorrected/Plots/CloureTest/Yields/%s/UE_ptTrigger%s.pdf",nameSave[part].Data(),ptTriggerBinRange[iPtTrigger].Data()));
    /*
    for (Int_t iPt = 0; iPt < nPtBins; iPt++) {
      TH1F * fHistGen;
      TH1F * fHistRec;
      fHistGenWithoutBg[iPt][iPtTrigger] = (TH1F*) fFile2->Get(Form("phiProj_withBckg_pT%s_ptTrigger%s",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));
      fHistRecWithoutBg[iPt][iPtTrigger] = (TH1F*) fFile->Get(Form("phiProj_withBckg_pT%s_ptTrigger%s",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));
      //fHistRecWithoutBg[iPt][iPtTrigger]->RebinX(2);
      //fHistRecWithoutBg[iPt][iPtTrigger]->Scale(2);
      TCanvas *can4 = Plotter::CreateCanvas("c4");
      fHistRecWithoutBg[iPt][iPtTrigger]->SetMarkerStyle(22);
      fHistGenWithoutBg[iPt][iPtTrigger]->SetMarkerStyle(22);
      fHistRecWithoutBg[iPt][iPtTrigger]->SetMarkerColor(kRed);
      fHistGenWithoutBg[iPt][iPtTrigger]->SetMarkerColor(kBlack);
      fHistGenWithoutBg[iPt][iPtTrigger]->SetTitle("");
      fHistRecWithoutBg[iPt][iPtTrigger]->SetTitle("");
      fHistGen = (TH1F*)fHistGenWithoutBg[iPt][iPtTrigger]->Clone();
      fHistRec = (TH1F*)fHistRecWithoutBg[iPt][iPtTrigger]->Clone();
      fHistRec->DrawCopy("p");
      fHistGen->DrawCopy("p same");
      TPaveText *pave4 = new TPaveText();
      Plotter::SetPaveText(pave4,42,0.05, 0, 0,33,0,0.7,0.9, 0.7,0.95);
      pave4->AddText("pp, 13.6 TeV");
      pave4->AddText(Form("h-%s",finalNames[part].Data()));
      pave4->AddText(Form("#font[12]{p}^{asso}_{T}:%s GeV/#font[12]{c}",ptBinRange[iPt].Data()));
      pave4->AddText(Form("#font[12]{p}^{trigg}_{T}:%s GeV/#font[12]{c}",ptTriggerBinRange[iPtTrigger].Data()));
      pave4->AddText("|#Delta#eta| < 1.1");
      pave4->Draw("same");
      TLegend *leg4 = Plotter::CreateLegend(0.55, 0.75, 0.45, 0.65,0.05);
      leg4->AddEntry(fHistGen,"Gen without Bg","pl");
      leg4->AddEntry(fHistRec,"Rec without Bg","pl");
      leg4->Draw("same");
      can4->Write(Form("phiProj_noBckg_pT%s_ptTrigger%s",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));
      //can4->SaveAs(Form("~/Desktop/EffCorrected/Plots/CloureTest/PhiProjection/phiProj_noBckg_pT%s_ptTrigger%s.pdf",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));
      TCanvas *can5 = Plotter::CreateCanvas("c5");
      fHistRec->Divide(fHistGen);
      fHistRec->Draw();
      can5->Write(Form("RecToGenRatio_pT%s_ptTrigger%s",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));
      //can5->SaveAs(Form("~/Desktop/EffCorrected/Plots/CloureTest/PhiProjection/RecToGenRatio_pT%s_ptTrigger%s.pdf",ptBinRange[iPt].Data(),ptTriggerBinRange[iPtTrigger].Data()));

      
    }
    */

  //fFileNew->Close();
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