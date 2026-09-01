#include "Plotter.h"

TH1F * GetBackgroundHist(TH1F* hist);
TH1F * GetBackgroundLongRange(TH1F* hist,TH2F * hist2d);
TH1F * GetBackgroundFlow(TH1F* hist,Int_t part, Double_t meanPtTrigg, Double_t ptAssoc, TFile *  fileFlow, TFile *  fileFlow_v3,Bool_t include_v3);

void PerformFeedDown(Int_t part=1,Int_t ptTriggBin = 0, Int_t multClass =0, Int_t bckg = 0, Int_t itype = 0){

  Int_t particleType =part;
  if(part==2)particleType=3;
  if(part==3)particleType=5;
  if(part==4)particleType=7;
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose","UESubtraction","DeltaEtaTight","MaterialBudget"};
  TString name[]={"K0Short","Lambda","AntiLambda","XiMinus","XiPlus","OmegaMinus","OmegaPlus","Pion"};
  TString finalNames[]={"K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})","#pi^{+}+#pi^{-}"};
  TString nameSave[]={"K0s","Lam","Xi","Omega","Pion"};
  TString multiplicityNames[]={"MB","0_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multiplicityPave[]={"MB","0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString InvMassRanges[] = {"Signal", "LeftBg", "RightBg"};
  Int_t nFile = sizeof(InvMassRanges) / sizeof(TString);

  const Int_t nPtBins = 9;
  Double_t ptBins[]={0.,1.,2.,3.,4.,6.,8.,10.,12,15};
  Double_t ptBins_err[nPtBins]={0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1};

  TFile* fFileCascade[3];
  TFile* fFileCascadePlus[3];
  for (Int_t i = 0; i < nFile; i++) {
    fFileCascade[i] = new TFile(Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",name[3].Data(),variationTypes[itype].Data(),InvMassRanges[i].Data(),name[3].Data(),multiplicityNames[multClass].Data()));
    fFileCascadePlus[i] = new TFile(Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",name[4].Data(),variationTypes[itype].Data(),InvMassRanges[i].Data(),name[4].Data(),multiplicityNames[multClass].Data()));
  }
  TFile* fFileEfficiency = new TFile(Form("../data/AnalysisResults_EfficiencyCalculate.root"));
  //TFile* fFileCascadeSpectrum = new TFile(Form("../data/AnalysisResults_Cascade.root"));
  TFile* fFileCascadeSpectrum = new TFile(Form("../data/AnalysisResults_Cascades.root"));
  TFile* fFileFeedDownMatrix = new TFile(Form("../data/AnalysisResults_FeedDownMatricx.root"));
    //得到总的feed down matrix
  TH2F* hCascadeMinusToLambda = (TH2F*) fFileFeedDownMatrix->Get("h-strange-correlation_id27698/hLambdaXiMinusFeeddownMatrix");
  TH2F* hCascadeZeroToLambda = (TH2F*) fFileFeedDownMatrix->Get("h-strange-correlation_id27698/hLambdaXiZeroFeeddownMatrix");
  hCascadeMinusToLambda->Add(hCascadeZeroToLambda);
  TH2F* hCascadePlusToAntiLambda = (TH2F*) fFileFeedDownMatrix->Get("h-strange-correlation_id27698/hAntiLambdaXiPlusFeeddownMatrix");
  TH2F* hCascadeZeroToAntiLambda = (TH2F*) fFileFeedDownMatrix->Get("h-strange-correlation_id27698/hAntiLambdaXiZeroFeeddownMatrix");
  hCascadePlusToAntiLambda->Add(hCascadeZeroToAntiLambda);
  hCascadeMinusToLambda->Add(hCascadePlusToAntiLambda);
  TH2F* hFeedDownMartrix = (TH2F*) hCascadeMinusToLambda->Clone();
  //hFeedDownMartrix->Draw("cloz");

  //得到最终的效率图（Lambda和AntiLambda放在一起）
  TH2F* hLambdaGen = (TH2F*) fFileEfficiency->Get(Form("h-strange-correlation/GeneratedWithPV/hLambda"));
  TH2F* hAntiLambdaGen = (TH2F*) fFileEfficiency->Get(Form("h-strange-correlation/GeneratedWithPV/hAntiLambda"));
  TH3F * hLambdaRec  = (TH3F *) fFileEfficiency->Get(Form("h-strange-correlation/hLambdaEtaVsPtVsPhi"));
  TH3F * hAntiLambdaRec  = (TH3F *) fFileEfficiency->Get(Form("h-strange-correlation/hAntiLambdaEtaVsPtVsPhi"));
  TH1F* hFinalEff = new TH1F("hFinalEff","",nPtBins,ptBins);

  hLambdaRec->GetYaxis()->SetRangeUser(-0.8,0.8);
  TH1F * lambdaPtRec = (TH1F*) hLambdaRec->Project3D("x");
  hAntiLambdaRec->GetYaxis()->SetRangeUser(-0.8,0.8);
  TH1F * antiLambdaPtRec = (TH1F*) hAntiLambdaRec->Project3D("x");
  hLambdaGen->GetYaxis()->SetRangeUser(-0.8,0.8);
  TH1F * lambdaPtGen = (TH1F*) hLambdaGen->ProjectionX();
  hAntiLambdaGen->GetYaxis()->SetRangeUser(-0.8,0.8);
  TH1F * antiLambdaPtGen = (TH1F*) hAntiLambdaGen->ProjectionX();
  for (Int_t iPt = 0; iPt < 9; iPt++){
    Float_t nLambdaGen=1;
    Float_t nAntiLambdaGen=1;
    nLambdaGen=lambdaPtGen->Integral(lambdaPtGen->FindBin(ptBins[iPt]),lambdaPtGen->FindBin(ptBins[iPt+1]-0.1));
    nAntiLambdaGen=antiLambdaPtGen->Integral(antiLambdaPtGen->FindBin(ptBins[iPt]),antiLambdaPtGen->FindBin(ptBins[iPt+1]-0.1));
    Float_t nLambdaRec=1;
    Float_t nAntiLambdaRec=1;
    nLambdaRec=lambdaPtRec->Integral(lambdaPtRec->FindBin(ptBins[iPt]),lambdaPtRec->FindBin(ptBins[iPt+1]-0.1));
    nAntiLambdaRec=antiLambdaPtRec->Integral(antiLambdaPtRec->FindBin(ptBins[iPt]),antiLambdaPtRec->FindBin(ptBins[iPt+1]-0.1));
    hFinalEff->SetBinContent(iPt+1, (nLambdaRec+nAntiLambdaRec)/(nLambdaGen+nAntiLambdaGen));
    hFinalEff->GetXaxis()->SetTitle("#font[52]{p}_{T} (GeV/#font[52]{c})");
    hFinalEff->GetYaxis()->SetTitle("#varepsilon");
    //Plotter::SetHist(hFinalEff,"",20,kBlack,1.2);
  }
  //hFinalEff->Draw();

  //TH3F* hCascadeMinusSpectrum = (TH3F*) fFileCascadeSpectrum->Get("h-strange-correlation/h3dXiMinusSpectrum");
  //TH3F* hCascadePlusSpectrum = (TH3F*) fFileCascadeSpectrum->Get("h-strange-correlation/h3dXiPlusSpectrum");
  TH2F* hCascadeMinusSpectrum = (TH2F*) fFileCascadeSpectrum->Get("h-strange-correlation_Cascade_id15160/Generated/hXiMinus");
  TH2F* hCascadePlusSpectrum = (TH2F*) fFileCascadeSpectrum->Get("h-strange-correlation_Cascade_id15160/Generated/hXiPlus");
  TH2F * fHistCorrectedCascade[nPtBins][3];
  TH2F * fHistFeedDown[nPtBins];
  TH2F* hFeedDownMartrixFinal = (TH2F*) hFeedDownMartrix->Clone();
  for (Int_t iPt = 0; iPt < 9; iPt++) {
    for (Int_t iFile = 0; iFile < nFile; iFile++) { // side-band subtraction for Cascade
      fHistCorrectedCascade[iPt][iFile] = (TH2F*)fFileCascade[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",name[3].Data(),iPt,ptTriggBin));
      fHistCorrectedCascade[iPt][iFile]->Add ((TH2F*)fFileCascadePlus[iFile]->Get(Form("fHistCorrected_%s_pt%d_ptTrigg%d",name[3+1].Data(),iPt,ptTriggBin)));
      if(iFile>0) fHistCorrectedCascade[iPt][0]->Add(fHistCorrectedCascade[iPt][iFile],-1);
    }
    //1.先投影得到各个区间的粒子数目；
    //TH1F * hist1DCascadePlus = (TH1F *) hCascadePlusSpectrum->Project3D("x");
    //TH1F * hist1DCascadeMinus = (TH1F *) hCascadeMinusSpectrum->Project3D("x");
    hCascadePlusSpectrum->GetYaxis()->SetRangeUser(-0.8,0.8);
    hCascadeMinusSpectrum->GetYaxis()->SetRangeUser(-0.8,0.8);
    TH1F * hist1DCascadePlus = (TH1F *) hCascadePlusSpectrum->ProjectionX();
    TH1F * hist1DCascadeMinus = (TH1F *) hCascadeMinusSpectrum->ProjectionX();
    Int_t nCascadePlus=1;
    Int_t nCascadeMinus=1;
    nCascadePlus=hist1DCascadePlus->Integral(hist1DCascadePlus->FindBin(ptBins[iPt]),hist1DCascadePlus->FindBin(ptBins[iPt+1]-0.1));
    nCascadeMinus=hist1DCascadeMinus->Integral(hist1DCascadeMinus->FindBin(ptBins[iPt]),hist1DCascadeMinus->FindBin(ptBins[iPt+1]-0.1));
    //hFeedDownMartrix->Draw("cloz");
    //2.用粒子数目修正各个区间（y轴是母粒子），存总图；
    for(int i = 0; i<hFeedDownMartrixFinal->GetXaxis()->GetNbins(); i++){
      hFeedDownMartrixFinal->SetBinContent(i+1, iPt+1, hFeedDownMartrix->GetBinContent(i+1,iPt+1)/(1*(nCascadePlus+nCascadeMinus)));
    }
  }
  hFeedDownMartrixFinal->SetStats(false); // 关闭统计框
  hFeedDownMartrixFinal->SetTitle("hFeedDownMatrix"); // 关闭统计框
  hFeedDownMartrixFinal->Draw("cloz");
  TFile * fFileNew = TFile::Open (Form("../data/FeedDown/%s/FeedDown_%s_ptTrigg%d.root",variationTypes[itype].Data(),multiplicityNames[multClass].Data(),ptTriggBin),"RECREATE");
  
  hFeedDownMartrixFinal->Write();
  hFinalEff->Write();
  //3.乘上sideband修正之后的图，存图。
  for (Int_t iPt = 0; iPt < 9; iPt++) {
    TH2F* fHistCorrectedCascade_[nPtBins];
    for (Int_t iPt2 = 1; iPt2 < 5; iPt2++) {
      Float_t feedDownScale=0;
      feedDownScale = hFeedDownMartrixFinal->GetBinContent(iPt+1, iPt2+1);
      fHistCorrectedCascade_[iPt2] = (TH2F*)fHistCorrectedCascade[iPt2][0]->Clone();
      fHistCorrectedCascade_[iPt2]->Scale(feedDownScale);
      fHistCorrectedCascade_[iPt2]->Write(Form("fFeedDown_Cascadept%d_Lambdapt%d_ptTrigg%d",iPt2,iPt,ptTriggBin));
    }
    fHistFeedDown[iPt] = (TH2F*) fHistCorrectedCascade_[1]->Clone();
    for (Int_t iPt3 = 1; iPt3 < 5; iPt3++) {
      if(iPt3>1) fHistFeedDown[iPt]->Add(fHistCorrectedCascade_[iPt3]);
    }
    //delete fHistCorrectedCascade_[nPtBins];
    Float_t efficiency=0;
    efficiency= hFinalEff->GetBinContent(iPt+1);
    fHistFeedDown[iPt]->Write(Form("fFeedDown_CascadetoLambda_pt%d_ptTrigg%d",iPt,ptTriggBin));
  
    fHistFeedDown[iPt]->Scale(1/efficiency);
    fHistFeedDown[iPt]->Write(Form("fFeedDown_CascadetoLambdapt%d_ptTrigg%d",iPt,ptTriggBin));
  }
  fFileNew->Close();
}
