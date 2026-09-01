#include "Plotter.h"

void CalculateWholeSystematics( Int_t part=0){

  TString nameSave[]={"K0s","Lam","Xi","Omega","Pion"};
  TString variationTypes[]={"K0Loose","K0Tight","MassTight","MassLoose","PVAcceptanceTight","TPCcrossedRowsTriggerTight","TPCcrossedRowsAssociatedTight", "TriggDCATight", "TPCPIDTight","TPCPIDLoose","UESubtraction","DeltaEtaTight"};
  TString multiplicityNames[]={"MB","0_1Mult","1_10Mult","10_20Mult","20_30Mult","30_40Mult","40_50Mult","50_70Mult","70_100Mult"};
  TString finalNames[]={"K_{S}^{0}","(#Lambda+#bar{#Lambda})","(#Xi^{+}+#Xi^{-})","(#Omega^{+}+#Omega^{-})","#pi^{+}+#pi^{-}"};
  TString multiplicityPave[]={"minBias","0-1%","1-10%","10-20%","20-30%","30-40%","40-50%","50-70%","70-100%"};
  TString regions[3] = {"Near", "Away", "UE"};
  Double_t ptTriggBins[]={2.,4.,6.,10.,50.};
  const Int_t nPtBins = 9;
  Double_t ptBins[]={0.,1.,2.,3.,4.,6.,8.,10.,12,15};
  Int_t ColorMult[] = {634, 628, 807, kOrange - 4, 797, 815, 418, 429, 867, 856, 601, kViolet, kPink + 9, kPink + 1, 1};


  gStyle->SetOptStat(0);

  for (Int_t region= 0; region<3; region++){
    for (Int_t multClass = 0; multClass< 1; multClass++){
        TFile * fFile = new TFile(Form("../data/Yields/%s/UncerRaw/UncerRaw_%s_%s.root",nameSave[part].Data(),regions[region].Data(),multiplicityNames[multClass].Data()));
        TFile * fFileNew = TFile::Open (Form("../data/Yields/%s/WholeUncer/Uncertainty_%s_%s.root",nameSave[part].Data(),regions[region].Data(),multiplicityNames[multClass].Data()),"RECREATE");
      for (Int_t ptTriggBin=0; ptTriggBin<4; ptTriggBin++){
        TH1D* fHistUncerraw[12];
        TH1D* fHistUncertanty =new TH1D("fHistUncertanty","",nPtBins,ptBins);
        TH1D* fHistK0Sel =new TH1D("fHistK0Sel","",nPtBins,ptBins);
        TH1D* fHistMass =new TH1D("fHistMass","",nPtBins,ptBins);
        TH1D* fHistPid =new TH1D("fHistPid","",nPtBins,ptBins);
        TH1D* fHistMaterialBudget =new TH1D("fHistMaterialBudget","",nPtBins,ptBins);
        
        Double_t max= 0.001;
        Double_t min= 0.;
        for (Int_t itype =0; itype<12; itype++){
          fHistUncerraw[itype] = (TH1D*) fFile->Get(Form("relatUncer_%s_%s_%s_%d",variationTypes[itype].Data(),regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
        }
        for(Int_t iPt=0; iPt<nPtBins; iPt++){
            
          if (iPt<=1) fHistMaterialBudget->SetBinContent(iPt+1,0.01);
          else fHistMaterialBudget->SetBinContent(iPt+1,0.005);
        }
        
        for(Int_t iPt=0; iPt<nPtBins; iPt++){
            
          Double_t val0 = fHistUncerraw[0]->GetBinContent(iPt+1);
          Double_t val1 = fHistUncerraw[1]->GetBinContent(iPt+1);
          Double_t valtypo = 0;
          if (val0>val1) valtypo= val0;
          else valtypo= val1;
          fHistK0Sel->SetBinContent(iPt+1,valtypo);
          Double_t val2 = fHistUncerraw[2]->GetBinContent(iPt+1);
          Double_t val3 = fHistUncerraw[3]->GetBinContent(iPt+1);
          Double_t valmass = 0;
          if (val2>val3) valmass= val2;
          else valmass= val3;
          fHistMass->SetBinContent(iPt+1,valmass);
          Double_t val4 = fHistUncerraw[4]->GetBinContent(iPt+1);
          Double_t val5 = fHistUncerraw[5]->GetBinContent(iPt+1);
          Double_t val6 = fHistUncerraw[6]->GetBinContent(iPt+1);
          Double_t val7 = fHistUncerraw[7]->GetBinContent(iPt+1);
          Double_t val8 = fHistUncerraw[8]->GetBinContent(iPt+1);
          Double_t val9 = fHistUncerraw[9]->GetBinContent(iPt+1);
          Double_t val10 = fHistUncerraw[10]->GetBinContent(iPt+1);
          Double_t val11 = fHistUncerraw[11]->GetBinContent(iPt+1);
          Double_t val12 = fHistMaterialBudget->GetBinContent(iPt+1);
          Double_t valpid = 0;
          if (val8>val9) valpid= val8;
          else valpid= val9;
          fHistPid->SetBinContent(iPt+1,valpid);
          Double_t val_tot2 = valtypo * valtypo + valmass * valmass + val4 * val4 + val5 * val5 + val6 * val6 + val7 * val7 + valpid * valpid + val10 * val10 + val11 * val11 + val12 * val12;
          //Double_t val_tot2 = valtypo * valtypo + valmass * valmass + val4 * val4 + val5 * val5 + val6 * val6 + val7 * val7 + valpid * valpid + val11 * val11;
          Double_t val_tot  = TMath::Sqrt(val_tot2);
          fHistUncertanty->SetBinContent(iPt+1,val_tot);
        }
        TCanvas *can = Plotter::CreateCanvas(Form("can_%s_%s_pttriger%d",regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
        fHistUncertanty->SetName(Form("fhistsyst_%s_%s_pttrigger%d",regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
        fHistUncertanty->GetYaxis()->SetTitle("Relative Uncertainty");
        fHistUncertanty->GetXaxis()->SetTitle("#font[52]{p}^{assoc}_{T} (GeV/#font[52]{c})");
        fHistUncertanty->GetYaxis()->SetRangeUser(0,1.4*fHistUncertanty->GetMaximum());
        fHistUncertanty->Write();
        fHistUncertanty->Draw();
        TPaveText *pave = new TPaveText();
        Plotter::SetPaveText(pave,42,0.04, 0, 0,33,0,0.15,0.40, 0.6,0.9);
        pave->SetTextAlign(12);
        pave->AddText("ALICE, Work in progress");
        pave->AddText("pp, 13.6 TeV");
        pave->AddText(Form("%s",multiplicityPave[multClass].Data()));
        pave->AddText(Form("h-%s",finalNames[part].Data()));
        pave->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}",ptTriggBins[ptTriggBin],ptTriggBins[ptTriggBin+1]));
        if(region==0)pave->AddText("Near-Side");
        if(region==1)pave->AddText("Away-Side");
        if(region==2)pave->AddText("Underlying event");
        pave->Draw("same");
        //can->Write();
        can->SaveAs(Form("../Plots/Yields/%s/WholeUncer/Uncer_%s_%s_%i.png",nameSave[part].Data(),regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
        
        delete can;

        TCanvas *cantotal = Plotter::CreateCanvas(Form("cantotal_%s_%s_pttriger%d",regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));

        fHistK0Sel->SetLineColor(kBlue);
        fHistMass->SetLineColor(ColorMult[7]);
        /*
        fHistUncerraw[4]->SetLineColor(ColorMult[1]);
        fHistUncerraw[5]->SetLineColor(kGreen);
        fHistUncerraw[6]->SetLineColor(ColorMult[7]);
        fHistUncerraw[7]->SetLineColor(ColorMult[9]);
        */
        fHistPid->SetLineColor(kRed);
        fHistK0Sel->GetYaxis()->SetRangeUser(0,1.3*fHistUncertanty->GetMaximum());
        fHistK0Sel->Draw("HIST");
        fHistMass->Draw("HIST same");
        fHistUncerraw[4]->SetLineColor(11);
        fHistUncerraw[5]->SetLineColor(12);
        fHistUncerraw[6]->SetLineColor(6);
        fHistUncerraw[7]->SetLineColor(7);
        fHistUncerraw[10]->SetLineColor(3);
        fHistUncerraw[11]->SetLineColor(8);
        fHistMaterialBudget->SetLineColor(ColorMult[0]);
        
        fHistPid->Draw("HIST same");
        fHistUncerraw[4]->Draw("HIST same");
        fHistUncerraw[5]->Draw("HIST same");
        fHistUncerraw[6]->Draw("HIST same");
        fHistUncerraw[7]->Draw("HIST same");
        fHistUncerraw[10]->Draw("HIST same");
        fHistUncerraw[11]->Draw("HIST same");
        fHistMaterialBudget->Draw("HIST same");
        fHistUncertanty->SetLineColor(kBlack);
        fHistUncertanty->SetLineWidth(2);
        fHistUncertanty->Draw("HIST same");
        TLegend *lg = Plotter::CreateLegend(0.15,0.45,0.6,0.9,0.03);
        lg->AddEntry(fHistK0Sel,"K0s Topology Cuts","l");
        lg->AddEntry(fHistMass,"K0s Mass Region","l");
        lg->AddEntry(fHistUncerraw[4],"PVAcceptance","l");
        lg->AddEntry(fHistUncerraw[5],"TPCcrossedRows for Trigger Particles","l");
        lg->AddEntry(fHistUncerraw[6],"TPCcrossedRows for Associated Particles","l");
        lg->AddEntry(fHistUncerraw[7],"DCA for Trigger Particles","l");
        lg->AddEntry(fHistUncerraw[10],"UE Subtraction","l");
        lg->AddEntry(fHistUncerraw[11],"DeltaEta Choice","l");
        lg->AddEntry(fHistPid,"TPC PID","l");
        lg->AddEntry(fHistMaterialBudget,"Material Budget","l");
        lg->AddEntry(fHistUncertanty,"Total Syst Uncertainty","l");
        lg->Draw("same");
        TPaveText *pave2 = new TPaveText();
        Plotter::SetPaveText(pave2,42,0.04, 0, 0,33,0,0.65,0.95, 0.65,0.95);
        pave2->AddText("ALICE, Work in progress");
        pave2->AddText("pp, 13.6 TeV");
        pave2->AddText(Form("%s",multiplicityPave[multClass].Data()));
        pave2->AddText(Form("h-%s",finalNames[part].Data()));
        pave2->AddText(Form("%g < #font[52]{p}^{trigg}_{T} < %g GeV/#font[52]{c}",ptTriggBins[ptTriggBin],ptTriggBins[ptTriggBin+1]));
        if(region==0)pave2->AddText("Near-Side");
        if(region==1)pave2->AddText("Away-Side");
        if(region==2)pave2->AddText("Underlying event");
        pave2->Draw("same");
        //cantotal->Write();
        cantotal->SaveAs(Form("../Plots/Yields/%s/UncerFromAll/UncerFromAll_%s_%s_%i.png",nameSave[part].Data(),regions[region].Data(),multiplicityNames[multClass].Data(),ptTriggBin));
        delete cantotal;
        delete fHistUncerraw[12];
        delete fHistK0Sel;
        delete fHistMass;
        delete fHistPid;
        delete fHistUncertanty;
        delete fHistMaterialBudget;

      }
      fFileNew->Close();
    }
  }
}
