#include "Plotter.h"

TH1F * GetBackgroundHist(TH1F* hist);
TH1F * GetBackgroundLongRange(TH1F* hist,TH2F * hist2d);
TH1F * GetBackgroundFlow(TH1F* hist,Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *  fileFlow, TFile *  fileFlow_v3,Bool_t include_v3);

void CalculateYield(Int_t part=0,Int_t ptTriggBin = 2, Int_t multClass =0, Int_t bckg = 0, Int_t itype = 0, bool doFeedDownCorrection = false){
  //part 0 for K0s, 1 for Lambdas , 2 for Cascades and 3 for Omegas.
  
  Int_t particleType =part;
  if(part==2)particleType=3;
  if(part==3)particleType=5;
  if(part==4)particleType=7;
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose","UESubtraction","DeltaEtaTight","MaterialBudget"};
  TString name[]={"K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus","Pion"};
  TString finalNames[]={"K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})","#pi^{+}+#pi^{-}"};
  TString nameSave[]={"K0s","Lam","Xi","Omega","Pion"};
  //TString multiplicityNames[]={"MB","0_0.01Mult","0.01_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityNames[]={"MB","0_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityPave[]={"MB","0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString nameBackground[] = {"flat","long_range","flow_modulation_v2","flow_modulation_v3"};
  Double_t etaRange = 1.1;
  if (itype==12) etaRange = 1.05;
  Double_t scaleFactor = 1;

  //TFile *fileFlow = new TFile("../data/Flow/prapared_flow_v2.root");
  //TFile *fileFlow_v3 = new TFile("../data/Flow/prapared_flow_v3.root");
  
  TFile * fFile[3];
  TFile * fFile2[3];
  TString InvMassRanges[] = {"Signal", "LeftBg", "RightBg"};
  // TString InvMassRanges[] = {"p"};
  Int_t nFile = sizeof(InvMassRanges) / sizeof(TString);

  for (Int_t i = 0; i < nFile; i++) {
    fFile[i] = new TFile(Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",name[particleType].Data(),variationTypes[itype].Data(),InvMassRanges[i].Data(),name[particleType].Data(),multiplicityNames[multClass].Data()));
    if(part>0&&part<4) fFile2[i] = new TFile(Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",name[particleType+1].Data(),variationTypes[itype].Data(),InvMassRanges[i].Data(),name[particleType+1].Data(),multiplicityNames[multClass].Data()));
  }

  TFile * fFileTrigger = new TFile("../data/AnalysisResults_24pprefLam.root");
  TH2F* histTriggers;
  TH1F* histPvz;
  if(part<2) {
    if(itype==0||itype == 5||itype>10) histTriggers = (TH2F*) fFileTrigger->Get("h-strange-correlation/sameEvent/TriggerParticlesV0");
    else histTriggers = (TH2F*) fFileTrigger->Get(Form("h-strange-correlation_%s/sameEvent/TriggerParticlesV0",variationTypes[itype].Data()));
  }
  else if(part<4)histTriggers = (TH2F*) fFileTrigger->Get("h-strange-correlation/sameEvent/TriggerParticlesCascade");
  else histTriggers = (TH2F*) fFileTrigger->Get("h-strange-correlation/sameEvent/TriggerParticlesPion");
  if (itype == 5) {
    histPvz = (TH1F*) fFileTrigger->Get("h-strange-correlation/EventQA/hPvz");
    scaleFactor = histPvz->Integral(histPvz->FindBin(-8+1e-5f),histPvz->FindBin(8-1e-5f))/histPvz->Integral(histPvz->FindBin(-10+1e-5f),histPvz->FindBin(10-1e-5f));
  }
  if (itype == 12) scaleFactor = 1.1/1.05;

  Double_t ptTriggBins[]={2.,4.,6.,10.,50.};
  if(multClass>0)histTriggers->GetYaxis()->SetRange(multClass,multClass);
  TH1F * hist1DTriggers = (TH1F *) histTriggers->ProjectionX();
  Float_t nTrigg=1;
  nTrigg=hist1DTriggers->Integral(hist1DTriggers->FindBin(ptTriggBins[ptTriggBin]),hist1DTriggers->FindBin(ptTriggBins[ptTriggBin+1]-0.1));
  //cout<<nTrigg<<endl;
  const Int_t nPtBins = 9;
  Double_t ptBins[]={0.,1.,2.,3.,4.,6.,8.,10.,12,15};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};
  TH2F * fHistCorrected[nPtBins][3];
  TH1F * fHistCorrectedProjection[nPtBins];
  TH2F * fHistMeasureLambda[nPtBins];
  TH1F * fHistSecondProjection[nPtBins];
  TH1F * fHistMeasureProjection[nPtBins];
  TH1F * fHistBckg[nPtBins];
  TH1F * fHistMeasureBckg[nPtBins];
  TH1F * fHistSecondBckg[nPtBins];
  TH2F * fHistFeedDown[nPtBins];
  Double_t yield_UE[nPtBins];
  Double_t yield_UE_error[nPtBins];
  Double_t yields[2][nPtBins];
  Double_t yields_err[2][nPtBins];
  Double_t yieldsMeasure[nPtBins];
  Double_t yieldsMeasure_err[nPtBins];
  Double_t yieldsSecond[nPtBins];
  Double_t yieldsSecond_err[nPtBins];
  Double_t yieldsMeasureNear[nPtBins];
  Double_t yieldsMeasureNear_err[nPtBins];
  Double_t yieldsSecondNear[nPtBins];
  Double_t yieldsSecondNear_err[nPtBins];
  Double_t yieldsMeasureAway[nPtBins];
  Double_t yieldsMeasureAway_err[nPtBins];
  Double_t yieldsSecondAway[nPtBins];
  Double_t yieldsSecondAway_err[nPtBins];
  Double_t yieldsMeasureUE[nPtBins];
  Double_t yieldsMeasureUE_err[nPtBins];
  Double_t yieldsSecondUE[nPtBins];
  Double_t yieldsSecondUE_err[nPtBins];

  if (part == 1 && doFeedDownCorrection){
    TFile* fFileFeedDown = new TFile(Form("../data/FeedDown/%s/FeedDown_%s_ptTrigg%d.root",variationTypes[itype].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
    for(Int_t iPt = 0; iPt < 9; iPt++){
      fHistFeedDown[iPt] = (TH2F*) fFileFeedDown->Get(Form("fFeedDown_CascadetoLambdapt%d_ptTrigg%d",iPt,ptTriggBin));
    }
  }
  TH1D * fHistNear = new TH1D("fHistNear","",nPtBins,ptBins);
  TH1D * fHistAway = new TH1D("fHistAway","",nPtBins,ptBins);
  TH1D * fHistUE = new TH1D("fHistUE","",nPtBins,ptBins);
  TH1D * fHistMeasure = new TH1D("fHistMeasure","",nPtBins,ptBins);
  TH1D * fHistSecond = new TH1D("fHistSecond","",nPtBins,ptBins);
  TH1D * fHistSecondNear = new TH1D("fHistSecondNear","",nPtBins,ptBins);
  TH1D * fHistSecondAway = new TH1D("fHistSecondAway","",nPtBins,ptBins);
  TH1D * fHistSecondUE = new TH1D("fHistSecondUE","",nPtBins,ptBins);
  TH1D * fHistMeasureNear = new TH1D("fHistMeasureNear","",nPtBins,ptBins);
  TH1D * fHistMeasureAway = new TH1D("fHistMeasureAway","",nPtBins,ptBins);
  TH1D * fHistMeasureUE = new TH1D("fHistMeasureUE","",nPtBins,ptBins);

  TFile * fFileNew = TFile::Open (Form("../data/Yields/%s/%s/Yields_%s_%s_fullrangePeak_11_%s_ptTrigg%d.root",nameSave[part].Data(),variationTypes[itype].Data(),nameSave[part].Data(),multiplicityNames[multClass].Data(),nameBackground[bckg].Data(),ptTriggBin),"RECREATE");

  hist1DTriggers->Write();
  
  for (Int_t iPt = 0; iPt < nPtBins; iPt++) {
    for (Int_t iFile = 0; iFile < nFile; iFile++) { // side-band subtraction
      fHistCorrected[iPt][iFile] = (TH2F*)fFile[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",name[particleType].Data(),iPt,ptTriggBin));
      if(part>0&&part<4)fHistCorrected[iPt][iFile]->Add ((TH2F*)fFile2[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",name[particleType+1].Data(),iPt,ptTriggBin)));
      if(iFile>0) fHistCorrected[iPt][0]->Add(fHistCorrected[iPt][iFile],-1);
    }
    if(bckg==1&&iPt==0){
      fHistUE->SetBinContent(iPt+1,0.001/(ptBins[iPt+1]-ptBins[iPt]));
      fHistNear->SetBinContent(iPt+1,0.001/(ptBins[iPt+1]-ptBins[iPt]));
      fHistAway->SetBinContent(iPt+1,0.001/(ptBins[iPt+1]-ptBins[iPt]));
      continue;
    }

    if (part == 1 && doFeedDownCorrection){
      fHistFeedDown[iPt]->SetName(Form("SecondLambda2dPt%d",iPt));
      fHistFeedDown[iPt]->Write();
      fHistMeasureLambda[iPt] = (TH2F*)fHistCorrected[iPt][0]->Clone(); 
      fHistCorrected[iPt][0]->Add(fHistFeedDown[iPt],-1);
      fHistFeedDown[iPt]->GetXaxis()->SetRangeUser(-etaRange,etaRange);
      fHistSecondProjection[iPt] = (TH1F *) fHistFeedDown[iPt]->ProjectionY();
      fHistSecondProjection[iPt]->Scale(1./fHistFeedDown[iPt]->GetYaxis()->GetBinWidth(2));
      fHistSecondProjection[iPt]->Scale(1./nTrigg);
      fHistSecondProjection[iPt]->SetName(Form("SecondLambdaProjectionPt%d",iPt));
      fHistSecondProjection[iPt]->Write();
      fHistMeasureLambda[iPt]->SetName(Form("MeasureLambdaPt%d",iPt));
      fHistMeasureLambda[iPt]->Write();
    }
    
    fHistCorrected[iPt][0]->Write();

    fHistCorrected[iPt][0]->GetXaxis()->SetRangeUser(-etaRange,etaRange);
    fHistCorrectedProjection[iPt] = (TH1F *) fHistCorrected[iPt][0]->ProjectionY();
    fHistCorrectedProjection[iPt]->Scale(1./fHistCorrected[iPt][0]->GetYaxis()->GetBinWidth(2));
    fHistCorrectedProjection[iPt]->Scale(1./nTrigg);

    if (part == 1 && doFeedDownCorrection){
      fHistMeasureLambda[iPt]->GetXaxis()->SetRangeUser(-etaRange,etaRange);
      fHistMeasureProjection[iPt] = (TH1F *) fHistMeasureLambda[iPt]->ProjectionY();
      fHistMeasureProjection[iPt]->Scale(1./fHistMeasureLambda[iPt]->GetYaxis()->GetBinWidth(2));
      fHistMeasureProjection[iPt]->Scale(1./nTrigg);
      fHistMeasureProjection[iPt]->SetName(Form("MeasureLambdaProjectionPt%d",iPt));
      fHistMeasureProjection[iPt]->Write();
    }

    Plotter::SetHistAxes(fHistCorrectedProjection[iPt],"#Delta#varphi","#frac{1}{N_{trigg}} #frac{dN}{d#Delta#varphi}");

    fHistCorrectedProjection[iPt]->SetName(Form("phiProj_withBckg_pT%d",iPt));
    fHistCorrectedProjection[iPt]->Write();
    if(bckg==0)fHistBckg[iPt] = GetBackgroundHist(fHistCorrectedProjection[iPt]);
    else {
      cout << "ERROR: Underlying Event not defined!!!!" << endl;
      return;
    }
    fHistBckg[iPt]->SetName(Form("underlying_ev_pT%d",iPt));

    fHistBckg[iPt]->Write();
    yield_UE[iPt]=fHistBckg[iPt]->IntegralAndError(fHistBckg[iPt]->GetXaxis()->GetFirst(),fHistBckg[iPt]->GetXaxis()->GetLast(),yield_UE_error[iPt],"width");
    yield_UE[iPt]=yield_UE[iPt]/50;
    yield_UE_error[iPt]=yield_UE_error[iPt]/50;
    fHistUE->SetBinContent(iPt+1,scaleFactor*yield_UE[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    fHistUE->SetBinError(iPt+1,scaleFactor*yield_UE_error[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    fHistCorrectedProjection[iPt]->Add(fHistBckg[iPt],-1);
    fHistCorrectedProjection[iPt]->SetName(Form("phiProj_noBckg_pT%d",iPt));
    fHistCorrectedProjection[iPt]->Write();

    yields[0][iPt]=fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(-TMath::Pi()/2),fHistCorrectedProjection[iPt]->FindBin(TMath::Pi()/2),yields_err[0][iPt],"width");
    yields[1][iPt]=fHistCorrectedProjection[iPt]->IntegralAndError(fHistCorrectedProjection[iPt]->FindBin(TMath::Pi()-TMath::Pi()/2),fHistCorrectedProjection[iPt]->FindBin(TMath::Pi()+TMath::Pi()/2),yields_err[1][iPt],"width");
    fHistAway->SetBinContent(iPt+1,scaleFactor*yields[1][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    fHistAway->SetBinError(iPt+1,scaleFactor*yields_err[1][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    if (itype == 12){
      fHistNear->SetBinContent(iPt+1,yields[0][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistNear->SetBinError(iPt+1,yields_err[0][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    }
    else {
      fHistNear->SetBinContent(iPt+1,scaleFactor*yields[0][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistNear->SetBinError(iPt+1,scaleFactor*yields_err[0][iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    }

    if(part == 1 && doFeedDownCorrection){
      yieldsMeasure[iPt]=fHistMeasureProjection[iPt]->IntegralAndError(1,fHistMeasureProjection[iPt]->GetXaxis()->GetNbins()+1,yieldsMeasure_err[iPt],"width");
      yieldsSecond[iPt]=fHistSecondProjection[iPt]->IntegralAndError(1,fHistSecondProjection[iPt]->GetXaxis()->GetNbins()+1,yieldsSecond_err[iPt],"width");
      //可以在这里重新对second lambda进行一个分类 重新弄出UE NS AS 然后作比
      fHistMeasure->SetBinContent(iPt+1,scaleFactor*yieldsMeasure[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasure->SetBinError(iPt+1,scaleFactor*yieldsMeasure_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecond->SetBinContent(iPt+1,scaleFactor*yieldsSecond[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecond->SetBinError(iPt+1,scaleFactor*yieldsSecond_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondBckg[iPt] = GetBackgroundHist(fHistSecondProjection[iPt]);
      fHistMeasureBckg[iPt] = GetBackgroundHist(fHistMeasureProjection[iPt]);

      fHistSecondBckg[iPt]->SetName(Form("SecondUE_pT%d",iPt));
      fHistSecondBckg[iPt]->Write();
      yieldsSecondUE[iPt]=fHistSecondBckg[iPt]->IntegralAndError(fHistSecondBckg[iPt]->GetXaxis()->GetFirst(),fHistSecondBckg[iPt]->GetXaxis()->GetLast(),yieldsSecondUE_err[iPt],"width");
      yieldsSecondUE[iPt]=yieldsSecondUE[iPt]/50;
      yieldsSecondUE_err[iPt]=yieldsSecondUE_err[iPt]/50;
      fHistSecondUE->SetBinContent(iPt+1,scaleFactor*yieldsSecondUE[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondUE->SetBinError(iPt+1,scaleFactor*yieldsSecondUE_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondProjection[iPt]->Add(fHistSecondBckg[iPt],-1);
      fHistSecondProjection[iPt]->SetName(Form("SecondphiProj_noBckg_pT%d",iPt));
      fHistSecondProjection[iPt]->Write();
      yieldsSecondNear[iPt]=fHistSecondProjection[iPt]->IntegralAndError(fHistSecondProjection[iPt]->FindBin(-TMath::Pi()/2),fHistSecondProjection[iPt]->FindBin(TMath::Pi()/2),yieldsSecondNear_err[iPt],"width");
      yieldsSecondAway[iPt]=fHistSecondProjection[iPt]->IntegralAndError(fHistSecondProjection[iPt]->FindBin(TMath::Pi()-TMath::Pi()/2),fHistSecondProjection[iPt]->FindBin(TMath::Pi()+TMath::Pi()/2),yieldsSecondAway_err[iPt],"width");
      fHistSecondAway->SetBinContent(iPt+1,scaleFactor*yieldsSecondAway[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondAway->SetBinError(iPt+1,scaleFactor*yieldsSecondAway_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondNear->SetBinContent(iPt+1,scaleFactor*yieldsSecondNear[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistSecondNear->SetBinError(iPt+1,scaleFactor*yieldsSecondNear_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));

      fHistMeasureBckg[iPt]->SetName(Form("MeasureUE_pT%d",iPt));
      fHistMeasureBckg[iPt]->Write();
      yieldsMeasureUE[iPt]=fHistMeasureBckg[iPt]->IntegralAndError(fHistMeasureBckg[iPt]->GetXaxis()->GetFirst(),fHistMeasureBckg[iPt]->GetXaxis()->GetLast(),yieldsMeasureUE_err[iPt],"width");
      yieldsMeasureUE[iPt]=yieldsMeasureUE[iPt]/50;
      yieldsMeasureUE_err[iPt]=yieldsMeasureUE_err[iPt]/50;
      fHistMeasureUE->SetBinContent(iPt+1,scaleFactor*yieldsMeasureUE[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasureUE->SetBinError(iPt+1,scaleFactor*yieldsMeasureUE_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasureProjection[iPt]->Add(fHistMeasureBckg[iPt],-1);
      fHistMeasureProjection[iPt]->SetName(Form("MeasurephiProj_noBckg_pT%d",iPt));
      fHistMeasureProjection[iPt]->Write();
      yieldsMeasureNear[iPt]=fHistMeasureProjection[iPt]->IntegralAndError(fHistMeasureProjection[iPt]->FindBin(-TMath::Pi()/2),fHistMeasureProjection[iPt]->FindBin(TMath::Pi()/2),yieldsMeasureNear_err[iPt],"width");
      yieldsMeasureAway[iPt]=fHistMeasureProjection[iPt]->IntegralAndError(fHistMeasureProjection[iPt]->FindBin(TMath::Pi()-TMath::Pi()/2),fHistMeasureProjection[iPt]->FindBin(TMath::Pi()+TMath::Pi()/2),yieldsMeasureAway_err[iPt],"width");
      fHistMeasureAway->SetBinContent(iPt+1,scaleFactor*yieldsMeasureAway[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasureAway->SetBinError(iPt+1,scaleFactor*yieldsMeasureAway_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasureNear->SetBinContent(iPt+1,scaleFactor*yieldsMeasureNear[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
      fHistMeasureNear->SetBinError(iPt+1,scaleFactor*yieldsMeasureNear_err[iPt]/(ptBins[iPt+1]-ptBins[iPt]));
    }
  }
  if(part == 1 && doFeedDownCorrection){
    fHistSecond->Divide(fHistMeasure);
    Plotter::SetHistAxes(fHistSecond,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistSecond,"",20,kBlack+1,1.);
    fHistSecond->Write();
    fHistMeasure->Write();
    Plotter::SetHistAxes(fHistSecondNear,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistSecondNear,"",20,kRed+1,1.);

    Plotter::SetHistAxes(fHistSecondAway,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistSecondAway,"",20,kBlue+1,1.);

    Plotter::SetHistAxes(fHistSecondUE,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistSecondUE,"",20,kGreen+1,1.);
    
    Plotter::SetHistAxes(fHistMeasureNear,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistMeasureNear,"",20,kRed+1,1.);

    Plotter::SetHistAxes(fHistMeasureAway,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistMeasureAway,"",20,kBlue+1,1.);

    Plotter::SetHistAxes(fHistMeasureUE,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
    Plotter::SetHist(fHistMeasureUE,"",20,kGreen+1,1.);
    fHistMeasureUE->Write();
    fHistSecondUE->Write();
    fHistMeasureNear->Write();
    fHistSecondNear->Write();
    fHistMeasureAway->Write();
    fHistSecondAway->Write();
    TH1F * fHistFeedDownFractionUE = (TH1F *) fHistSecondUE->Clone();
    fHistFeedDownFractionUE->Divide(fHistMeasureUE);
    fHistFeedDownFractionUE->Write("fHistFeedDownFractionUE");
    TH1F * fHistFeedDownFractionNear = (TH1F *) fHistSecondNear->Clone();
    fHistFeedDownFractionNear->Divide(fHistMeasureNear);
    fHistFeedDownFractionNear->Write("fHistFeedDownFractionNear");
    TH1F * fHistFeedDownFractionAway = (TH1F *) fHistSecondAway->Clone();
    fHistFeedDownFractionAway->Divide(fHistMeasureAway);
    fHistFeedDownFractionAway->Write("fHistFeedDownFractionAway");
  }
  Plotter::SetHistAxes(fHistNear,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistNear,"",20,kRed+1,1.);

  Plotter::SetHistAxes(fHistAway,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistAway,"",20,kBlue+1,1.);

  Plotter::SetHistAxes(fHistUE,"#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})","1/#font[52]{N}_{Trigg}d#font[52]{N}/d#font[52]{p}_{T}");
  Plotter::SetHist(fHistUE,"",20,kGreen+1,1.);

  TCanvas *can = Plotter::CreateCanvas("c");
  gStyle->SetErrorX(0.01);
  can->GetPadSave()->SetLogy();

  fHistNear->GetYaxis()->SetRangeUser(0.00000001,1.5*fHistNear->GetMaximum());
  //cout<<fHistUE->GetMinimum()<<"  "<<fHistNear->GetMaximum()<<endl;
  fHistNear->DrawCopy("");
  fHistAway->DrawCopy("p same");
  fHistUE->DrawCopy("p same");
  fHistNear->Write();
  fHistAway->Write();
  fHistUE->Write();

  TPaveText *pave = new TPaveText();
  Plotter::SetPaveText(pave,42,0.05, 0, 0,33,0,0.55,0.95, 0.65,0.95);
  pave->AddText("ALICE, Work in Progress");
  pave->AddText("pp, 13.6 TeV");
  pave->AddText(Form("%s",multiplicityPave[multClass].Data()));
  pave->AddText(Form("h-%s",finalNames[part].Data()));
  pave->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}",ptTriggBins[ptTriggBin],ptTriggBins[ptTriggBin+1]));
  //pave->AddText("|#Delta#eta| < 1.1");
  pave->AddText(Form("|#Delta#eta| < %.1f",etaRange));
  pave->Draw("same");

  TLegend *leg = Plotter::CreateLegend(0.15, 0.45, 0.15, 0.45,0.05);

  leg->AddEntry(fHistNear,"Near-side, |#Delta#varphi|<#pi/2","pl");
  leg->AddEntry(fHistAway,"Away-side, |#Delta#varphi-#pi|<#pi/2","pl");
  leg->AddEntry(fHistUE,"Underlying event #times 1/50","pl");
  leg->Draw("same");

  can->SaveAs(Form("../Plots/Yields/%s/%s/Corrected/Yield_%s_%s_fullrangePeak_11_%s_ptTrigg%d.pdf",nameSave[part].Data(),variationTypes[itype].Data(),nameSave[part].Data(),multiplicityNames[multClass].Data(),nameBackground[bckg].Data(),ptTriggBin));
  //can->SaveAs(Form("../Plots/Yields/%s/apass6/Corrected/Yield_%s_%s_fullrangePeak_11_%s_ptTrigg%d.pdf",nameSave[part].Data(),nameSave[part].Data(),multiplicityNames[multClass].Data(),nameBackground[bckg].Data(),ptTriggBin));
  fFileNew->Close();
  
}
/*
//____________________________________________________________________
TH1F * GetBackgroundHist(TH1F* hist){

  // Int_t bins[8]={1,2,3,4,33,34,35,36};
  // Int_t bins[6]={1,2,3,16,17,18};
  Double_t value =0;
  Double_t err=0;
  Double_t minimum =0;

  for (size_t i = 0; i < 4; i++) {
    minimum = hist->GetMinimum(minimum);
    value+= minimum ;//hist->GetBinContent(bins[i]);
    err+=TMath::Power(hist->GetBinError(hist->FindBin(minimum)),2);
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
*/
//____________________________________________________________________
TH1F * GetBackgroundHist(TH1F* hist){
  // ---> options for extracting the UE
  
  // n.b. like this the extraction will still depend on bin width
  //      could be explored better
  
  // option 1: the neighbourhood (two bins) of pi/2
  std::vector<int> option1bins={hist->FindBin(0.5f*TMath::Pi()-1e-5f), hist->FindBin(0.5f*TMath::Pi()+1e-5f)};
  
  // option 2: the neighbourhood (two bins) of -pi/2 and +3pi/2
  std::vector<int> option2bins={hist->FindBin(1.5f*TMath::Pi()-1e-5f), hist->FindBin(-0.5f*TMath::Pi()+1e-5f)};
  
  // option 3: the combination of option 1 and 2
  std::vector<int> option3bins={hist->FindBin(0.5f*TMath::Pi()-1e-5f), hist->FindBin(0.5f*TMath::Pi()+1e-5f), hist->FindBin(1.5f*TMath::Pi()-1e-5f), hist->FindBin(-0.5f*TMath::Pi()+1e-5f)};
  
  // option 4: actual minimum bin (classical)
  std::vector<int> option4bins={hist->GetMinimumBin()};
  
  Double_t value =0;
  Double_t err=0;
  Double_t minimum =0;
  std::vector chosenOption = option4bins;

  for (size_t i = 0; i < chosenOption.size(); i++) {
    // one of the four options above
    value+=hist->GetBinContent(chosenOption[i]);
    err+=TMath::Power(hist->GetBinError(chosenOption[i]),2);
  }
  err=TMath::Sqrt(err);
  value=value/chosenOption.size();
  err=err/chosenOption.size();

  TH1F* bckg = (TH1F*) hist->Clone();
  for (size_t iPhi = 1; iPhi < hist->GetXaxis()->GetNbins()+1; iPhi++) {
    bckg->SetBinContent(iPhi,value);
    bckg->SetBinError(iPhi,err);
  }
  //cout<<err/value<<endl;
  return bckg;
}
//____________________________________________________________________
TH1F * GetBackgroundLongRange(TH1F* hist,TH2F * hist2d){

  hist2d->GetXaxis()->SetRangeUser(-1.5,-1.1);
  TH1F * projLeft = (TH1F*)hist2d->ProjectionY();

  hist2d->GetXaxis()->SetRangeUser(1.1,1.5);
  TH1F * projRight = (TH1F*)hist2d->ProjectionY();

  TH1F * histBckg = (TH1F*) projLeft->Clone();
  histBckg->Add(projRight);

  TH1F * fHistZyam = GetBackgroundHist(hist);

  histBckg->Scale(hist->GetBinContent(36)/histBckg->GetBinContent(36));
  // for (size_t i = 16; i < histBckg->GetXaxis()->GetNbins(); i++) {
  //   histBckg->SetBinContent(i+1,fHistZyam->GetBinContent(i+1));
  //   histBckg->SetBinError(i+1,fHistZyam->GetBinError(i+1));
  // }
   // histBckg->Scale(hist->GetBinContent(17)/histBckg->GetBinContent(17));

  return histBckg;
}
//____________________________________________________________________
TH1F * GetBackgroundFlow(TH1F* hist, Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *  fileFlow, TFile *  fileFlow_v3, Bool_t include_v3){

  // Int_t bins[8]={1,2,3,4,33,34,35,36};
  Int_t bins[6]={1,2,3,16,17,18};
  Double_t value =0;

  for (size_t i = 0; i < 6; i++) {
    value+=hist->GetBinContent(bins[i]);
  }
  value=value/6;

  TGraphErrors * trigg = (TGraphErrors * ) fileFlow->Get("v2_charged");
  TGraphErrors * assoc;
  if(part==0) assoc = (TGraphErrors * ) fileFlow->Get("v2_K0_Combined");
  else if(part==1) assoc = (TGraphErrors * ) fileFlow->Get("v2_Lambda_Combined");
  else if(part==4) assoc = (TGraphErrors * ) fileFlow->Get("v2_Pion_Combined");
  else {
    cout << "ERROR!! Cascade v2 not available!!! ";
    return 0x0;
  }

  TF1 * bcgkFunction;
  if(include_v3){
    TGraphErrors * trigg_v3 = (TGraphErrors * ) fileFlow_v3->Get("v3_charged");
    TGraphErrors * assoc_3;
    if(part==0) assoc_3 = (TGraphErrors * ) fileFlow_v3->Get("v3_K0_Combined");
    else if(part==1) assoc_3 = (TGraphErrors * ) fileFlow_v3->Get("v3_Lambda_Combined");
    else if(part==4) assoc_3 = (TGraphErrors * ) fileFlow_v3->Get("v3_Pion_Combined");
    else {
      cout << "ERROR!! Cascade v2 not available!!! ";
      return 0x0;
    }

    bcgkFunction = new TF1("bcgkFunction","[0]*(1+2*[1]*([2]*TMath::Cos(2*x)+[3]*TMath::Cos(3*x)))",-TMath::Pi()/2,3/2*TMath::Pi());
    bcgkFunction->SetParameter(0,value);

    bcgkFunction->SetParameter(1,trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2,assoc->Eval(ptAssoc));
    bcgkFunction->SetParameter(3,assoc_3->Eval(ptAssoc));

  }else{
    bcgkFunction = new TF1("bcgkFunction","[0]*(1+2*[1]*[2]*TMath::Cos(2*x))",-TMath::Pi()/2,3/2*TMath::Pi());
    cout << value << endl;
    cout << trigg->Eval(meanPtTrigg) << endl;
    bcgkFunction->SetParameter(0,value);

    bcgkFunction->SetParameter(1,trigg->Eval(meanPtTrigg));
    cout << assoc->Eval(ptAssoc) << endl;
    bcgkFunction->SetParameter(2,assoc->Eval(ptAssoc));
  }


  TH1F * bckg = (TH1F *)hist->Clone();

  for (Int_t i = 0; i < bckg->GetXaxis()->GetNbins(); i++) {
    bckg->SetBinContent(i+1,bcgkFunction->Eval(bckg->GetBinCenter(i+1)));
  }
  return bckg;

}
