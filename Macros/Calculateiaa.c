#include "Plotter.h"
#include <iostream>
#include "TFile.h"
#include "TMath.h"
void Calculateiaa()
{
  TH1D *pbpbHistNear[2];
  TH1D *pbpbHistAway[2];
  TH1D *pbpbHistNearClone[2];
  TH1D *pbpbHistAwayClone[2];
  TH1D *pprefHistNear[2];
  TH1D *pprefHistAway[2];
  TString particle[] = {"K0s", "Lambda"};
  TString ppreffolder = "692635Cppref24aq_pass1_mediumv0";
  TString pbpbfolder = "693769Cpbpbv0all";
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  Float_t ptRanges[] = {0, 1, 2, 3, 4, 6, 8, 10, 12, 15};
  Float_t etaRange = 1;
  TFile *iaafile = new TFile(Form("../analysisresult/%s/Yields/K0s/Default/Iaa_%s.root", pbpbfolder.Data(), multiplicityNames[1].Data()), "recreate");
  TFile *resultfile = new TFile(Form("/home/mima/下载/Macros/analysisresult/%s/AnalysisResults.root", pbpbfolder.Data()));

  for (int part = 0; part < 2; part++)
  {
    TFile *fFileppref = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_MB_fullrangePeak_11_flat_ptTrigg1.root", ppreffolder.Data(), particle[part].Data(), particle[part].Data()));
    TFile *fFilepbpb = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[1].Data()));
    if (!fFileppref || !fFilepbpb)
    {
      std::cerr << "Error: Could not open one of the files!" << std::endl;
      return;
    }

    for (int iPt = 1; iPt < 6; iPt++)
    {
      TCanvas *c1 = new TCanvas(Form("c1_%d", iPt), "", 800, 600);
      TH1D *phiProj_noBckgpbpb = (TH1D *)fFilepbpb->Get(Form("phiProj_noBckg_pT%d", iPt));
      TH1D *phiProj_noBckgpp = (TH1D *)fFileppref->Get(Form("phiProj_noBckg_pT%d", iPt));
      if (!phiProj_noBckgpbpb)
      {
        std::cout << Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[1].Data()) << std::endl;
        std::cout << "could not retrieve pbpb histogram: " << Form("phiProj_noBckg_pT%d", iPt) << std::endl;
        continue;
      }
      if (!phiProj_noBckgpp)
      {
        std::cout << "could not retrieve pp histogram: " << Form("phiProj_noBckg_pT%d", iPt) << std::endl;
        continue;
      }
      double high = std::max(phiProj_noBckgpbpb->GetMaximum(), phiProj_noBckgpp->GetMaximum());
      double bottom = std::min(phiProj_noBckgpbpb->GetMinimum(), phiProj_noBckgpp->GetMinimum());
      phiProj_noBckgpbpb->GetYaxis()->SetRangeUser(1.1 * bottom, high * 1.1);
      phiProj_noBckgpbpb->Draw();
      phiProj_noBckgpp->Draw("same");
      phiProj_noBckgpbpb->SetMarkerColor(kRed);
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);

      pave->AddText(Form("h-%s", finalNames[part].Data()));
      pave->AddText("8 < #font[12]{p}^{trigg}_{T} < 15 GeV/#font[12]{c}");
      pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", ptRanges[iPt], ptRanges[iPt + 1]));
      pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
      pave->Draw("same");
      TLegend *leg = new TLegend(0.4, 0.8, 0.7, 0.95);
      leg->SetTextSize(0.03);
      leg->AddEntry(phiProj_noBckgpbpb, "Pb-Pb (Flow subtracted)", "pl");
      leg->AddEntry(phiProj_noBckgpp, "p-p (Flat bkg subtracted)", "pl");
      leg->Draw("same");
      c1->SaveAs(Form("../analysisresult/%s/Plots/Yields/%s/Default/Corrected/Comparison_%d.png", pbpbfolder.Data(), particle[part].Data(), iPt));
      delete c1;
    }
    pprefHistNear[part] = (TH1D *)fFileppref->Get("fHistNear");
    pprefHistAway[part] = (TH1D *)fFileppref->Get("fHistAway");
    pbpbHistNear[part] = (TH1D *)fFilepbpb->Get("fHistNear");
    pbpbHistAway[part] = (TH1D *)fFilepbpb->Get("fHistAway");
    pbpbHistNearClone[part] = (TH1D *)pbpbHistNear[part]->Clone();
    pbpbHistAwayClone[part] = (TH1D *)pbpbHistAway[part]->Clone();

    pbpbHistNear[part]->Divide(pprefHistNear[part]);
    pbpbHistAway[part]->Divide(pprefHistAway[part]);
  }

  TCanvas *can = new TCanvas("c", "", 1000, 300);
  TPad *pad1 = new TPad("pad1", "Upper Pad", 0, 0, 0.5, 1);
  TPad *pad2 = new TPad("pad2", "Lower Pad", 0.5, 0, 1, 1);
  pad1->SetMargin(0.12, 0, 0.15, 0.1);
  pad2->SetMargin(0, 0.05, 0.15, 0.1);
  pad1->Draw();
  pad2->Draw();

  TLine *line = new TLine(1, 1, 8, 1);
  line->SetLineColor(kPink); // 粉色
  line->SetLineStyle(2);
  line->SetLineWidth(2);

  double nearwidth = 1;
  double awaywidth = 1.2;
  TLegend *legn = Plotter::CreateLegend(0.3, 0.5, 0.7, 0.9, 0.05);

  TPaveText *paven = new TPaveText();
  TPaveText *pavea = new TPaveText();
  Plotter::SetPaveText(paven, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
  Plotter::SetPaveText(pavea, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
  paven->AddText(Form("Near-side, |#Delta#varphi|<%.1f", nearwidth));
  pavea->AddText(Form("Away-side, |#Delta#varphi-#pi|<%.1f", awaywidth));
  for (int i = 0; i < 2; i++)
  {
    legn->AddEntry(pbpbHistAway[i], Form("Hadron-%s", finalNames[i].Data()), "pl");
    pbpbHistNear[i]->GetXaxis()->SetRangeUser(i + 1, 8);
    pbpbHistAway[i]->GetXaxis()->SetRangeUser(i + 1, 8);
    pbpbHistNear[i]->GetYaxis()->SetRangeUser(0, 5);
    pbpbHistAway[i]->GetYaxis()->SetRangeUser(0, 5);
    pbpbHistNear[i]->GetYaxis()->SetTitle("I_{AA}");
    pad1->cd();
    if (i == 0)
    {
      pbpbHistNear[i]->SetMarkerColor(i + 3);
      pbpbHistNear[i]->SetLineColor(i + 3);
      pbpbHistNear[i]->Draw("EP");
    }
    else
    {
      pbpbHistNear[i]->SetMarkerColor(i + 3);
      pbpbHistNear[i]->SetLineColor(i + 3);
      pbpbHistNear[i]->Draw("EP same");
    }
    paven->Draw("same");
    line->Draw("same");

    pad2->cd();
    if (i == 0)
    {
      pbpbHistAway[i]->SetMarkerColor(i + 3);
      pbpbHistAway[i]->SetLineColor(i + 3);
      pbpbHistAway[i]->Draw("EP");
    }
    else
    {
      pbpbHistAway[i]->SetMarkerColor(i + 3);
      pbpbHistAway[i]->SetLineColor(i + 3);
      pbpbHistAway[i]->Draw("EP same");
    }
    pavea->Draw("same");
    line->Draw("same");
    legn->Draw("same");
  }
  can->SaveAs(Form("../analysisresult/%s/Plots/Yields/K0s/Default/Corrected/IAA.png", pbpbfolder.Data()));
  delete can;

  pbpbHistNearClone[1]->Divide(pbpbHistNearClone[0]);
  pbpbHistAwayClone[1]->Divide(pbpbHistAwayClone[0]);
  pprefHistNear[1]->Divide(pprefHistNear[0]);
  pprefHistAway[1]->Divide(pprefHistAway[0]);
  for (int i = 1; i < 6; i++)
  {
    std::cout << pprefHistNear[1]->GetBinContent(i) << std::endl;
  }

  float hlk = 2.5;
  TLegend *legn1 = Plotter::CreateLegend(0.3, 0.5, 0.7, 0.9, 0.05);
  TPaveText *pave1 = new TPaveText();
  TPaveText *pave2 = new TPaveText();
  Plotter::SetPaveText(pave1, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
  Plotter::SetPaveText(pave2, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);
  pave1->AddText("Pb-Pb");
  pave2->AddText("PPref");
  legn1->AddEntry(pbpbHistAwayClone[1], "AwaySide", "pl");
  legn1->AddEntry(pbpbHistNearClone[1], "NearSide", "pl");
  TCanvas *can1 = new TCanvas("c", "", 1000, 300);
  TPad *pad3 = new TPad("pad3", "Upper Pad", 0, 0, 0.5, 1);
  TPad *pad4 = new TPad("pad4", "Lower Pad", 0.5, 0, 1, 1);
  pad3->SetMargin(0.12, 0, 0.15, 0.1);
  pad4->SetMargin(0, 0.05, 0.15, 0.1);
  pad3->Draw();
  pad4->Draw();
  pad3->cd();
  pbpbHistNearClone[1]->GetYaxis()->SetTitle("#frac{Yield #Lambda}{Yield K^{0}_{S}}");
  pbpbHistNearClone[1]->SetMarkerColor(kRed);
  pbpbHistNearClone[1]->SetLineColor(kRed);
  pbpbHistNearClone[1]->GetXaxis()->SetRangeUser(2, 8);
  pbpbHistNearClone[1]->GetYaxis()->SetRangeUser(0, hlk);
  pbpbHistNearClone[1]->Draw("EP");
  pbpbHistAwayClone[1]->SetMarkerColor(kBlue);
  pbpbHistAwayClone[1]->SetLineColor(kBlue);
  pbpbHistAwayClone[1]->GetXaxis()->SetRangeUser(2, 8);
  pbpbHistAwayClone[1]->Draw("EP same");
  pave1->Draw("same");
  pad4->cd();
  pprefHistNear[1]->SetMarkerColor(kRed);
  pprefHistNear[1]->SetLineColor(kRed);
  pprefHistNear[1]->GetXaxis()->SetRangeUser(1, 8);
  pprefHistNear[1]->GetYaxis()->SetRangeUser(0, hlk);
  pprefHistNear[1]->Draw("EP");
  pprefHistAway[1]->SetMarkerColor(kBlue);
  pprefHistAway[1]->SetLineColor(kBlue);
  pprefHistAway[1]->GetXaxis()->SetRangeUser(1, 8);
  pprefHistAway[1]->Draw("EP same");
  legn1->Draw("same");
  pave2->Draw("same");
  can1->SaveAs(Form("../analysisresult/%s/Plots/Yields/K0s/Default/Corrected/LKratio.png", pbpbfolder.Data()));
  delete can1;

  iaafile->Close();
}
