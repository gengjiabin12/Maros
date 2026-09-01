#include "Plotter.h"

void ScaleMixing(TH2F * histMix);

void MixingCorrection(TString particle="K0Short", TString region = "Signal", Int_t mult_i = 0, Int_t itype = 0) {
  // Define multiplicity bins - now includes "MB" as one option
  TString multBinsName[] = {"MB", "0_1Mult", "1_10Mult", "10_20Mult", "20_30Mult", 
                           "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  
  TString variationTypes[] = {"Default", "K0Loose", "K0Tight", "MassTight", "MassLoose", 
                             "PVAcceptanceTight", "TPCcrossedRowsTriggerTight",
                             "TPCcrossedRowsAssociatedTight", "TriggDCATight", 
                             "TPCPIDTight", "TPCPIDLoose"};

  TFile * fFile = new TFile(Form("../data/AnalysisResults_%s_Expanded.root", variationTypes[itype].Data()));
  THnF* same = (THnF*) fFile->Get(Form("Same_%s_%s_Expanded", particle.Data(), region.Data()));
  same->Sumw2();
  
  // Only set multiplicity range if not MB (mult_i == 0)
  if (mult_i > 0) {
    same->GetAxis(5)->SetRange(mult_i, mult_i);  // Adjusted index since MB is now at 0
  }

  THnF* mix = (THnF*) fFile->Get(Form("Mixed_%s_%s_Expanded", particle.Data(), region.Data()));
  mix->Sumw2();
  
  if (mult_i > 0) {
    mix->GetAxis(5)->SetRange(mult_i, mult_i);  // Adjusted index since MB is now at 0
  }

  const Int_t nPtBins = 9;
  const Int_t nPtTriggBins = 4;
  TH2F * fHistCorrected[nPtBins][nPtTriggBins];
  TH1F * fHistCorrected1D[nPtBins][nPtTriggBins];  // Used for all cases now
  TH2F * fHistSame[nPtBins][nPtTriggBins];
  TH2F * fHistMix[nPtBins][nPtTriggBins];
  TH2F * fHistMixProjection[nPtBins][nPtTriggBins][10];
  TH2F * fHistSameProjection[nPtBins][nPtTriggBins][10];
  
  Int_t nPVbins = 10;
  if (itype != 0) nPVbins = 3;

  TFile * fFileNew = TFile::Open(Form("../data/MixCorrected/%s/%s/MixCorrected_%s_%s_%s.root", 
                                    particle.Data(), variationTypes[itype].Data(), region.Data(), 
                                    particle.Data(), multBinsName[mult_i].Data()), "RECREATE");

  for (Int_t iPtTrigg = 0; iPtTrigg < nPtTriggBins; iPtTrigg++) {
    same->GetAxis(3)->SetRange(iPtTrigg+1, iPtTrigg+1);
    mix->GetAxis(3)->SetRange(iPtTrigg+1, iPtTrigg+1);

    for (Int_t iPt = 0; iPt < nPtBins; iPt++) {
      same->GetAxis(4)->SetRange(1, nPVbins);
      mix->GetAxis(4)->SetRange(1, nPVbins);

      same->GetAxis(2)->SetRange(iPt+1, iPt+1);
      mix->GetAxis(2)->SetRange(iPt+1, iPt+1);

      fHistSame[iPt][iPtTrigg] = (TH2F *) same->Projection(0,1);
      fHistSame[iPt][iPtTrigg]->SetName(Form("fHistSame_%s_pt%d_ptTrigg%d", particle.Data(), iPt, iPtTrigg));
      fHistSame[iPt][iPtTrigg]->Scale(1./fHistSame[iPt][iPtTrigg]->GetXaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Scale(1./fHistSame[iPt][iPtTrigg]->GetYaxis()->GetBinWidth(2));
      fHistSame[iPt][iPtTrigg]->Write();

      fHistMix[iPt][iPtTrigg] = (TH2F *) mix->Projection(0,1);
      fHistMix[iPt][iPtTrigg]->SetName(Form("fHistMixed_%s_pt%d_ptTrigg%d", particle.Data(), iPt, iPtTrigg));
      ScaleMixing(fHistMix[iPt][iPtTrigg]);
      fHistMix[iPt][iPtTrigg]->Write();

      // For MB case (mult_i == 0), we only use the first PV bin (iPvz=0)
      // For other cases, we use all PV bins
      Int_t pvStart = (mult_i == 0) ? 0 : 0;
      Int_t pvEnd = (mult_i == 0) ? 0 : nPVbins-1;

      for (Int_t iPvz = pvStart; iPvz <= pvEnd; iPvz++) {
        if (mult_i > 0) {  // Only set PVz range for non-MB cases
          same->GetAxis(4)->SetRange(iPvz+1, iPvz+1);
          mix->GetAxis(4)->SetRange(iPvz+1, iPvz+1);
        }

        fHistSameProjection[iPt][iPtTrigg][iPvz] = (TH2F *) same->Projection(0,1);
        fHistSameProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistSame_%s_pt%d%d_ptTrigg%d", 
                                                             particle.Data(), iPvz, iPt, iPtTrigg));

        fHistMixProjection[iPt][iPtTrigg][iPvz] = (TH2F *) mix->Projection(0,1);
        fHistMixProjection[iPt][iPtTrigg][iPvz]->SetName(Form("fHistMix_%s_pt%d%d_ptTrigg%d", 
                                                            particle.Data(), iPvz, iPt, iPtTrigg));
        
        if (mult_i > 0) {  // Only write PVz-separated histograms for non-MB cases
          fHistMixProjection[iPt][iPtTrigg][iPvz]->Write();
        }

        ScaleMixing(fHistMixProjection[iPt][iPtTrigg][iPvz]);
        fHistSameProjection[iPt][iPtTrigg][iPvz]->Divide(fHistMixProjection[iPt][iPtTrigg][iPvz]);
        
        if (mult_i > 0) {  // Only write PVz-separated histograms for non-MB cases
          fHistSameProjection[iPt][iPtTrigg][iPvz]->Write();
        }

        if(iPvz == 0) {
          fHistCorrected[iPt][iPtTrigg] = (TH2F*)fHistSameProjection[iPt][iPtTrigg][iPvz]->Clone();
          fHistCorrected[iPt][iPtTrigg]->SetName(Form("fHistCorrected_%s_pt%d_ptTrigg%d", 
                                                    particle.Data(), iPt, iPtTrigg));
        } else {
          fHistCorrected[iPt][iPtTrigg]->Add(fHistSameProjection[iPt][iPtTrigg][iPvz]);
        }
      }

      // Set histogram properties
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->SetTitle("#Delta#eta");
      fHistCorrected[iPt][iPtTrigg]->GetXaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->SetTitle("#Delta#varphi");
      fHistCorrected[iPt][iPtTrigg]->GetYaxis()->CenterTitle();
      fHistCorrected[iPt][iPtTrigg]->GetZaxis()->SetTitle("#frac{d^{2}N}{d#Delta#eta d#Delta#varphi}");
      fHistCorrected[iPt][iPtTrigg]->SetTitle(Form("h-%s, p_{T}^{assoc} bin: %d, p_{T}^{trigg} bin: %d", 
                                                 particle.Data(), iPt, iPtTrigg));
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

      // Create and write 1D projections for all cases
      fHistCorrected1D[iPt][iPtTrigg] = (TH1F*) fHistCorrected[iPt][iPtTrigg]->ProjectionY();
      fHistCorrected1D[iPt][iPtTrigg]->Write(Form("fHistCorrected1D_%s_pt%d_ptTrigg%d", 
                                                 particle.Data(), iPt, iPtTrigg));
    }
  }
  fFileNew->Close();
}

//____________________________________________________________________
void ScaleMixing(TH2F * histMix) {
    Int_t nPhiBins = histMix->GetYaxis()->GetNbins();
    Int_t bin0 = histMix->GetXaxis()->FindBin(0.);
    Double_t scale = 0.;

    for(Int_t iBinPhi = nPhiBins/2; iBinPhi < nPhiBins; iBinPhi++) {
        scale += histMix->GetBinContent(bin0, iBinPhi+1);
    }
    scale = scale/(nPhiBins/2);

    if(scale != 0) histMix->Scale(1./scale);
    cout << "scale     "<< scale << endl;
};
