#include "Plotter.h"
#include <iostream>
#include <vector>
#include "TFile.h"
#include "TLine.h"
#include "TMath.h"
void Calculateclosuretest()
{
  TH1D *pbpbHistNear[2];
  TH1D *pbpbHistAway[2];
  TH1D *pbpbHistNearClone[2];
  TH1D *pbpbHistAwayClone[2];
  TH1D *pprefHistNear[2];
  TH1D *pprefHistAway[2];
  TString particle[] = {"K0s", "Lambda"};
  TString particlename[] = {"Trigger", "K0Short", "Lambda", "AntiLambda", "XiMinus", "XiPlus", "OmegaMinus", "OmegaPlus"};
  TString pbpbfolder = "731193MCLHC25f3gpClouret_t";
  TString pbpbfolder_reco = "727948MCLHC25f3gpClouret_t";
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  Float_t ptRanges[] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};
  Float_t etaRange = 1;
  bool useDiffFile = 1;
  TFile *closurefile = new TFile(Form("../analysisresult/%s/ClosureTest/Closure_%s.root", pbpbfolder.Data(), multiplicityNames[1].Data()), "recreate");
  TFile *fFilepbpb_reco;
  TFile *fFilepbpb_gen;
  TString tempfile = useDiffFile ? pbpbfolder_reco : pbpbfolder;
  TFile *analysisFilepbpb_reco = new TFile(Form("../analysisresult/%s/AnalysisResults.root", tempfile.Data()));
  TFile *analysisFilepbpb_gen = new TFile(Form("../analysisresult/%s/AnalysisResults.root", pbpbfolder.Data()));
  TH1D *recoPart;
  TH1D *genPart;
  TH2F *triggerParticle_reco = (TH2F *)analysisFilepbpb_reco->Get("h-strange-correlation/sameEvent/TriggerParticlesV0");
  recoPart = (TH1D *)triggerParticle_reco->ProjectionX("trigreco", 1, 1);
  recoPart->GetXaxis()->SetRangeUser(8, 15);
  TCanvas *c1 = new TCanvas("c1", "", 4200, 3500);
  c1->Divide(2, 2);
  for (int i = 0; i < 4; i++)
  {
    c1->cd(i + 1);
    THnF *assoparticle_reco;
    THnF *assoparticle_recoBg;
    TH3F *Particle_gen = (TH3F *)analysisFilepbpb_gen->Get(Form("h-strange-correlation/ClosureTest/h%s", particlename[i].Data()));
    if (i != 0)
    {
      assoparticle_reco = (THnF *)analysisFilepbpb_reco->Get(Form("h-strange-correlation/h%sEtaVsPtVsPhiVsCent", particlename[i].Data()));
      for (int ndim = 0; ndim < assoparticle_reco->GetNdimensions(); ndim++)
      {
        assoparticle_reco->GetAxis(ndim)->SetRange(1, assoparticle_reco->GetAxis(ndim)->GetNbins());
      }
      assoparticle_recoBg = (THnF *)analysisFilepbpb_reco->Get(Form("h-strange-correlation/h%sEtaVsPtVsPhiVsCentBg", particlename[i].Data()));
      for (int ndim = 0; ndim < assoparticle_recoBg->GetNdimensions(); ndim++)
      {
        assoparticle_recoBg->GetAxis(ndim)->SetRange(1, assoparticle_recoBg->GetAxis(ndim)->GetNbins());
      }
      assoparticle_reco->Add(assoparticle_recoBg, -1);
      recoPart = assoparticle_reco->Projection(0);
      recoPart->GetXaxis()->SetRangeUser(1, 8);
      genPart = Particle_gen->ProjectionX("", 1, Particle_gen->GetYaxis()->GetNbins(), 1, Particle_gen->GetZaxis()->GetNbins());
    }
    else
    {
      genPart = Particle_gen->ProjectionX("triggGen", 1, Particle_gen->GetYaxis()->GetNbins(), 1, 1);
    }
    if (!assoparticle_reco)
    {
      std::cerr << "Error: Could not retrieve THnF for particle: " << particlename[i].Data() << std::endl;
      continue;
    }
    std::cout << "道路" << std::endl;

    recoPart->SetTitle(Form("%s", particlename[i].Data()));
    // 设置 recoPart 为红色点
    recoPart->SetMarkerColor(kRed);
    recoPart->SetMarkerStyle(20); // 20 = 圆点
    recoPart->SetMarkerSize(1.0); // 调整大小
    recoPart->Draw("PE");

    // 设置 genPart 为黑色点
    genPart->SetMarkerColor(kBlack);
    genPart->SetMarkerStyle(20); // 同样用圆点
    genPart->SetMarkerSize(1.0);
    genPart->Draw("PEsame");
    if (i == 0)
    {
      TLegend *leg = new TLegend(0.7, 0.7, 0.9, 0.9); // x1, y1, x2, y2 (NDC坐标)
      leg->AddEntry(recoPart, "Reco Particle", "p");  // "p" 表示绘制点
      leg->AddEntry(genPart, "Gen Particle", "p");
      leg->Draw();
    }
  }
  c1->SaveAs(Form("../analysisresult/%s/ClosureTest/spectrum.png", pbpbfolder.Data()));
  delete c1;
  for (int part = 0; part < 2; part++)
  {
    std::cout << "Processing particle: " << particle[part].Data() << std::endl;
    fFilepbpb_reco = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", tempfile.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[1].Data()));
    fFilepbpb_gen = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_ct_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[1].Data()));

    if (!fFilepbpb_reco || !fFilepbpb_gen)
    {
      std::cerr << "Error:ndimn one of the files!" << std::endl;
      return;
    }

    TCanvas *c1 = new TCanvas(Form("c1_%d", part), "", 4200, 3500);
    c1->Divide(3, 3);
    for (int iPt = 1; iPt < sizeof(ptRanges) / sizeof(ptRanges[0]); iPt++)
    {
      c1->cd(iPt);
      TH1D *phiProj_reco = (TH1D *)fFilepbpb_reco->Get(Form("phiProj_withBckg_pT%d", iPt));
      TH1D *phiProj_gen = (TH1D *)fFilepbpb_gen->Get(Form("phiProj_withBckg_pT%d", iPt));
      TH1D *phiProj_genclone = (TH1D *)phiProj_gen->Clone(Form("phiProj_gen_clone_pT%d", iPt));
      if (!phiProj_reco)
      {
        std::cout << Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg4.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[1].Data()) << std::endl;
        std::cout << "could not retrieve pbpb histogram: " << Form("phiProj_withBckg_pT%d", iPt) << std::endl;
        continue;
      }
      if (!phiProj_gen)
      {
        std::cout << "could not retrieve pp histogram: " << Form("phiProj_withBckg_pT%d", iPt) << std::endl;
        continue;
      }
      TPad *pad1 = new TPad("pad1", "pad1", 0, 0.2, 1, 1, -1, -1, 1);
      pad1->SetMargin(0.1, 0.1, 0.2, 1);
      TPad *pad2 = new TPad("pad2", "pad2", 0, 0, 1, 0.2, -1, -1, -1);
      pad2->SetMargin(0.1, 0.1, 0.3, 0);
      pad1->Draw();
      pad1->cd();
      std::cout << phiProj_reco->GetMaximum() << std::endl;
      double high = std::max(phiProj_reco->GetMaximum(), phiProj_gen->GetMaximum());
      double bottom = std::min(phiProj_reco->GetMinimum(), phiProj_gen->GetMinimum());
      phiProj_reco->GetYaxis()->SetRangeUser(0.8 * bottom, high * 1.2);
      phiProj_reco->GetYaxis()->SetTitleFont(43);
      phiProj_reco->GetYaxis()->SetTitleSize(20);
      phiProj_reco->Draw();
      phiProj_gen->Draw("same");
      phiProj_reco->SetMarkerColor(kRed);
      TPaveText *pave = new TPaveText();
      Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.55, 0.97, 0.5, 0.95);

      pave->AddText(Form("h-%s", finalNames[part].Data()));
      pave->AddText("8 < #font[12]{p}^{trigg}_{T} < 15 GeV/#font[12]{c}");
      pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", ptRanges[iPt - 1], ptRanges[iPt]));
      pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
      pave->Draw("same");
      TLegend *leg = new TLegend(0.4, 0.8, 0.7, 0.95);
      leg->SetTextSize(0.03);
      leg->AddEntry(phiProj_reco, "Reco", "pl");
      leg->AddEntry(phiProj_gen, "Gen", "pl");
      leg->Draw("same");
      pad2->Draw();
      pad2->cd();
      phiProj_genclone->Divide(phiProj_reco);
      phiProj_genclone->GetYaxis()->SetTitle("#frac{Gen}{Reco}");
      phiProj_genclone->GetYaxis()->SetNdivisions(305);
      phiProj_genclone->GetYaxis()->SetLabelFont(43);
      phiProj_genclone->GetYaxis()->SetLabelSize(15);
      phiProj_genclone->GetYaxis()->SetTitleFont(43);
      phiProj_genclone->GetYaxis()->SetTitleSize(15);
      phiProj_genclone->GetYaxis()->SetTitleOffset(1.5);
      phiProj_genclone->GetXaxis()->SetLabelFont(43);
      phiProj_genclone->GetXaxis()->SetLabelSize(10);
      phiProj_genclone->GetXaxis()->SetTitle("#Delta#varphi");
      phiProj_genclone->GetXaxis()->SetTitleOffset(0.9);
      phiProj_genclone->GetXaxis()->SetTitleFont(43);
      phiProj_genclone->GetXaxis()->SetTitleSize(15);
      phiProj_genclone->Draw("same");
      TLine *line1 = new TLine(phiProj_genclone->GetXaxis()->GetXmin(), 1.0, phiProj_genclone->GetXaxis()->GetXmax(), 1.0);
      line1->SetLineStyle(2);
      line1->SetLineColor(kGray + 2);
      line1->Draw("same");
    }
    c1->SaveAs(Form("../analysisresult/%s/ClosureTest/Comparison_%s.png", pbpbfolder.Data(), particle[part].Data()));
    delete c1;
  }
  closurefile->Close();
}
