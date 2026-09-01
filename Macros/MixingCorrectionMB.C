#include "Plotter.h"

void ScaleMixing(TH2F * histMix);

void MixingCorrectionMB(TString particle="K0Short",TString region = "Signal",Int_t mult_i = 0, Int_t itype = 0){
  // TString multBinsName[]={"0_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_60Mult","60_70Mult","70_80Mult","80_90Mult","90_100Mult"};
  // TString multBinsName[]={"0_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString multBinsName[]={"MB"};
  TString variationTypes[]={"Default","K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose"};
  // TString multBinsName[]={"0_70Mult"};
  
  TFile * fFile = new TFile (Form("../data/AnalysisResults_%s_Expanded.root",variationTypes[itype].Data()));
  //TFile * fFile = new TFile (Form("../data/AnalysisResults_apass6_Expanded.root"));
  THnF* same = (THnF*) fFile->Get(Form("Same_%s_%s_Expanded",particle.Data(),region.Data()));
  same->Sumw2();
  // same->GetAxis(5)->SetRange(mult_i+1,mult_i+1);
  // same->GetAxis(5)->SetRange(1,7);

  // TFile * fFileMix = new TFile ("../data/Convolution.root");
  THnF* mix = (THnF*) fFile->Get(Form("Mixed_%s_%s_Expanded",particle.Data(),region.Data()));
  mix->Sumw2();
  // if(!mix) cout << "no mix!!" << endl;
  // mix->GetAxis(5)->SetRange(mult_i+1,mult_i+1);
  // mix->GetAxis(5)->SetRange(1,7);

  const Int_t nPtBins = 9;
  const Int_t nPtTriggBins = 4;
  TH2F * fHistCorrected[nPtBins][nPtTriggBins];
  TH1F * fHistCorrected1D[nPtBins][nPtTriggBins];
  TH2F * fHistSame[nPtBins][nPtTriggBins];
  TH2F * fHistMix[nPtBins][nPtTriggBins];
  TH2F * fHistMixProjection[nPtBins][nPtTriggBins][10];
  TH2F * fHistSameProjection[nPtBins][nPtTriggBins][10];
  TFile * fFileNew = TFile::Open (Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root",particle.Data(),variationTypes[itype].Data(),region.Data(),particle.Data(),multBinsName[mult_i].Data()),"RECREATE");
  //TFile * fFileNew = TFile::Open (Form("../data/MixCorrected/%s/apass6/MixCorrected_%s_%s_%s.root",particle.Data(),region.Data(),particle.Data(),multBinsName[mult_i].Data()),"RECREATE");
  for (Int_t iPtTrigg = 0; iPtTrigg < nPtTriggBins; iPtTrigg++) {
    same->GetAxis(3)->SetRange(iPtTrigg+1,iPtTrigg+1);
    mix->GetAxis(3)->SetRange(iPtTrigg+1,iPtTrigg+1);

    for (Int_t iPt = 0; iPt < nPtBins; iPt++) {

      same->GetAxis(4)->SetRange(1,10);
      mix->GetAxis(4)->SetRange(1,10);

      same->GetAxis(2)->SetRange(iPt+1,iPt+1);
      mix->GetAxis(2)->SetRange(iPt+1,iPt+1);

      fHistSame[iPt][iPtTrigg] = (TH2F *) same->Projection(0,1);
      //fHistSame[iPt][iPtTrigg]->Sumw2();
      fHistSame[iPt][iPtTrigg]->SetName(Form("fHistSame_%s_pt%d_ptTrigg%d",particle.Data(),iPt,iPtTrigg));
      //fHistSame[iPt][iPtTrigg]->Sumw2();
      // fHistSame[iPt][iPtTrigg]->RebinY(2);
      // fHistSame[iPt][iPtTrigg]->RebinX(2);
      fHistSame[iPt][iPtTrigg]->Scale(1./fHistSame[iPt][iPtTrigg]->GetXaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Scale(1./fHistSame[iPt][iPtTrigg]->GetYaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Write();

      fHistMix[iPt][iPtTrigg] = (TH2F *) mix->Projection(0,1);
      //fHistMix[iPt][iPtTrigg]->Sumw2();
      // fHistMix[iPt][iPtTrigg] = (TH2F *)fFileMix->Get(Form("fHistConvolution2d%s_pt%i_PtTriggerbin%i",particle.Data(),iPt,iPtTrigg));
      fHistMix[iPt][iPtTrigg]->SetName(Form("fHistMixed_%s_pt%d_ptTrigg%d",particle.Data(),iPt,iPtTrigg));
      //fHistMix[iPt][iPtTrigg]->Sumw2();
      // fHistMix[iPt][iPtTrigg]->RebinY(2);
      // fHistMix[iPt][iPtTrigg]->RebinX(2);
      ScaleMixing(fHistMix[iPt][iPtTrigg]);
      fHistMix[iPt][iPtTrigg]->Write();

      // for (Int_t iPvz = 0; iPvz < 10; iPvz++) {
        // same->GetAxis(4)->SetRange(iPvz+1,iPvz+1);
        // mix->GetAxis(4)->SetRange(iPvz+1,iPvz+1);
        Int_t iPvz=0;
        fHistSameProjection[iPt][iPtTrigg][iPvz] = (TH2F *) same->Projection(0,1);
        fHistSameProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistSame_%s_pt%d%d_ptTrigg%d",particle.Data(),iPvz,iPt,iPtTrigg));
        //fHistSameProjection[iPt][iPtTrigg][iPvz]->Sumw2();
        // fHistSameProjection[iPt][iPtTrigg][iPvz]->RebinY(2);
        // fHistSameProjection[iPt][iPtTrigg][iPvz]->RebinX(2);

        fHistMixProjection[iPt][iPtTrigg][iPvz] = (TH2F *) mix->Projection(0,1);
        // fHistMixProjection[iPt][iPtTrigg][iPvz] = (TH2F *)fFileMix->Get(Form("fHistConvolution2d%s_pt%i_PtTriggerbin%i",particle.Data(),iPt,iPtTrigg));
        //fHistMixProjection[iPt][iPtTrigg][iPvz]->Sumw2();
        fHistMixProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistMix_%s_pt%d%d_ptTrigg%d",particle.Data(),iPvz,iPt,iPtTrigg));
        fHistMixProjection[iPt][iPtTrigg][iPvz]->Write();
        // fHistMixProjection[iPt][iPtTrigg][iPvz]->RebinY(2);
        // fHistMixProjection[iPt][iPtTrigg][iPvz]->RebinX(2);

        ScaleMixing(fHistMixProjection[iPt][iPtTrigg][iPvz]);
        fHistSameProjection[iPt][iPtTrigg][iPvz]->Divide(fHistMixProjection[iPt][iPtTrigg][iPvz]);
        //fHistSameProjection[iPt][iPtTrigg][iPvz]->Write();
        //fHistCorrected[iPt][iPtTrigg]->Sumw2();
        if(iPvz==0){
          fHistCorrected[iPt][iPtTrigg]=(TH2F*)fHistSameProjection[iPt][iPtTrigg][iPvz]->Clone();
          fHistCorrected[iPt][iPtTrigg]->SetName(Form("fHistCorrected_%s_pt%d_ptTrigg%d",particle.Data(),iPt,iPtTrigg));
        }else fHistCorrected[iPt][iPtTrigg]->Add(fHistSameProjection[iPt][iPtTrigg][iPvz]);

      // }

      // fHistCorrected[iPt][iPtTrigg]->Scale(1./fHistCorrected[iPt][iPtTrigg]->GetXaxis()->GetBinWidth(2));
      // fHistCorrected[iPt][iPtTrigg]->Scale(1./fHistCorrected[iPt][iPtTrigg]->GetYaxis()->GetBinWidth(2));

      //Plotter::Set2DHistAxes(fHistCorrected[iPt][iPtTrigg],"#Delta#eta","#Delta#varphi","#frac{d^{2}N}{d#Delta#eta d#Delta#varphi}",Form("h-%s, p_{T}^{assoc} bin: %d, p_{T}^{trigg} bin: %d",particle.Data(),iPt,iPtTrigg));
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitle("#Delta#eta");
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitle("#Delta#varphi");
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitle("#frac{d^{2}N}{d#Delta#eta d#Delta#varphi}");
      fHistCorrected[iPt][iPtTrigg]->SetTitle(Form("h-%s, p_{T}^{assoc} bin: %d, p_{T}^{trigg} bin: %d", particle.Data(), iPt, iPtTrigg));
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitleSize(0.055);
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitleOffset(1.);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitleOffset(1.);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitleOffset(1.5);
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetLabelSize(0.045);
      fHistCorrected[iPt][iPtTrigg]->SetStats(kFALSE);

      fHistCorrected[iPt][iPtTrigg]->Write();
      fHistCorrected1D[iPt][iPtTrigg] = (TH1F*) fHistCorrected[iPt][iPtTrigg]->ProjectionY();
      fHistCorrected1D[iPt][iPtTrigg]->Write(Form("fHistCorrected1D_%s_pt%d_ptTrigg%d",particle.Data(),iPt,iPtTrigg));
    }

  }
  fFileNew->Close();
}
//____________________________________________________________________
void ScaleMixing(TH2F * histMix){
    Int_t nPhiBins = histMix->GetYaxis()->GetNbins();
    Int_t bin0 =histMix->GetXaxis()->FindBin(0.);
    Double_t scale=0.;

    for(Int_t iBinPhi=nPhiBins/2; iBinPhi<nPhiBins; iBinPhi++){
        scale+=histMix->GetBinContent(bin0,iBinPhi+1);
    }
    scale=scale/(nPhiBins/2);

    if(scale!=0) histMix->Scale(1./scale);
    cout << "scale     "<< scale << endl;

};