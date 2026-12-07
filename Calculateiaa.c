#include "THn.h"
#include "Plotter.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TLatex.h"
#include "TLine.h"
#include "TMath.h"
#include "TSystem.h"
#include <algorithm>
#include <cmath>
#include <iostream>
void Calculateiaa() {
  TH1D *pbpbHistNear[2];
  TH1D *pbpbHistAway[2];
  TH1D *pbpbHistNearClone[2];
  TH1D *pbpbHistAwayClone[2];
  TH1D *pprefHistNear[2];
  TH1D *pprefHistAway[2];
  TString particle[] = {"K0s", "Lambda"};
  TString ppreffolder = "774139CpprefLHC24aq_pass1_medium";
  TString pbpbfolder = "802638CLHC26_PbPb_pass1";
  TString finalNames[] = {"K_{S}^{0}", "(#Lambda+#bar{#Lambda})", "(#Xi^{+}+#Xi^{-})", "(#Omega^{+}+#Omega^{-})", "#pi^{+}+#pi^{-}"};
  TString multiplicityNames[] = {"MB", "0_5Mult", "5_10Mult", "10_20Mult", "20_30Mult", "30_40Mult", "40_50Mult", "50_70Mult", "70_100Mult"};
  TString multiplicityPave[] = {"MB", "0-5%", "5-10%", "10-20%", "20-30%", "30-40%", "40-50%", "50-70%", "70-100%"};
  Float_t ptRanges[] = {1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8};
  Float_t etaRange = 1;
  TFile *resultfile = new TFile(Form("/home/mima/下载/Macros/analysisresult/%s/AnalysisResults.root", pbpbfolder.Data()));
  TH1D *naRatio[2][9] = {nullptr}; // [part][multClass] Near/Away 比值，循环外统一画
  TGraphErrors *iaaGraphs[2][2][9] = {}; // [side: away/near][part][multClass]
  const int cols[6] = {kBlack, kRed, kGreen + 2, kBlue, kMagenta + 1, kOrange + 7};
  for (int multClass = 1; multClass < 7; multClass++) {
    TFile *iaafile = new TFile(Form("../analysisresult/%s/Yields/K0s/Default/Iaa_%s.root", pbpbfolder.Data(), multiplicityNames[multClass].Data()), "recreate");
    for (int part = 0; part < 2; part++) {
      // 每个粒子单独一张：该中心度下 9 个 pT bin 的 Comparison（3x3）
      TCanvas *cAll = new TCanvas(Form("cAll_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()), "", 1800, 1800);
      cAll->Divide(3, 3);
      TFile *fFileppref = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_MB_fullrangePeak_11_flat_ptTrigg1.root", ppreffolder.Data(), particle[part].Data(), particle[part].Data()));
      TFile *fFilepbpb = new TFile(Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[multClass].Data()));
      if (!fFileppref || !fFilepbpb) {
        std::cerr << "Error: Could not open one of the files!" << std::endl;
        return;
      }
      int ptshift = part == 0 ? 0 : 2;
      for (int iPt = 1 + ptshift; iPt < sizeof(ptRanges) / sizeof(ptRanges[0]); iPt++) {
        cAll->cd(iPt - ptshift); // 第 iPt 格（3x3 布局）
        TH1D *phiProj_noBckgpbpb = (TH1D *)fFilepbpb->Get(Form("phiProj_noBckg_pT%d", iPt));
        TH1D *phiProj_noBckgpp = (TH1D *)fFileppref->Get(Form("phiProj_noBckg_pT%d", iPt));
        if (!phiProj_noBckgpbpb) {
          std::cout << Form("../analysisresult/%s/Yields/%s/Default/Yields_%s_%s_fullrangePeak_11_flat_ptTrigg1.root", pbpbfolder.Data(), particle[part].Data(), particle[part].Data(), multiplicityNames[multClass].Data()) << std::endl;
          std::cout << "could not retrieve pbpb histogram: " << Form("phiProj_noBckg_pT%d", iPt) << std::endl;
          continue;
        }
        if (!phiProj_noBckgpp) {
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
        Plotter::SetPaveText(pave, 42, 0.05, 0, 0, 33, 0, 0.45, 0.97, 0.40, 0.80);

        pave->AddText(Form("h-%s", finalNames[part].Data()));
        pave->AddText(Form("%s", multiplicityPave[multClass].Data())); // ← 中心度
        pave->AddText("8 < #font[12]{p}^{trigg}_{T} < 15 GeV/#font[12]{c}");
        pave->AddText(Form("%g < #font[12]{p}^{assoc}_{T} < %g GeV/#font[12]{c}", ptRanges[iPt - 1], ptRanges[iPt]));
        pave->AddText(Form("|#Delta#eta| < %.1f", etaRange));
        pave->Draw("same");
        TLegend *leg = new TLegend(0.4, 0.75, 0.75, 0.98);
        leg->SetTextSize(0.04);
        leg->AddEntry(phiProj_noBckgpbpb, "Pb-Pb (Flow subtracted)", "pl");
        leg->AddEntry(phiProj_noBckgpp, "p-p (Flat bkg subtracted)", "pl");
        leg->Draw("same");
        // 这张 png 对应的两个直方图也写进 iaafile
        iaafile->cd();
        phiProj_noBckgpbpb->Write(Form("phiProj_noBckg_pbpb_%s_pT%d", particle[part].Data(), iPt), TObject::kOverwrite);
        phiProj_noBckgpp->Write(Form("phiProj_noBckg_ppref_%s_pT%d", particle[part].Data(), iPt), TObject::kOverwrite);
      }
      pprefHistNear[part] = (TH1D *)fFileppref->Get("fHistNear");
      pprefHistAway[part] = (TH1D *)fFileppref->Get("fHistAway");
      pbpbHistNear[part] = (TH1D *)fFilepbpb->Get("fHistNear");
      pbpbHistAway[part] = (TH1D *)fFilepbpb->Get("fHistAway");
      pbpbHistNearClone[part] = (TH1D *)pbpbHistNear[part]->Clone();
      pbpbHistAwayClone[part] = (TH1D *)pbpbHistAway[part]->Clone();

      pbpbHistNear[part]->Divide(pprefHistNear[part]);
      pbpbHistAway[part]->Divide(pprefHistAway[part]);
      // 只移动绘图点，保留直方图原始 pT bin 和 IAA 数值。
      for (int side = 0; side < 2; side++) {
        TH1D *hist = side == 0 ? pbpbHistAway[part] : pbpbHistNear[part];
        TGraphErrors *graph = new TGraphErrors();
        graph->SetName(Form("iaa_%s_%s_%s", side == 0 ? "away" : "near", particle[part].Data(), multiplicityNames[multClass].Data()));
        graph->SetMarkerStyle(part == 0 ? 20 : 24); // K0s 实心圆，Lambda 空心圆
        graph->SetMarkerSize(1.15);
        graph->SetMarkerColor(cols[multClass - 1]);
        graph->SetLineColor(cols[multClass - 1]);
        const double xShift = part == 0 ? 0.06 : -0.06; // GeV/c，K0s 偏右
        const double xMin = part == 0 ? 1.0 : 2.0;
        for (int bin = 1; bin <= hist->GetNbinsX(); bin++) {
          const double x = hist->GetBinCenter(bin);
          const double y = hist->GetBinContent(bin);
          const double error = hist->GetBinError(bin);
          if (x < xMin || x > 8.0 || !std::isfinite(y) || !std::isfinite(error) || (y == 0. && error == 0.))
            continue;
          const int point = graph->GetN();
          graph->SetPoint(point, x + xShift, y);
          graph->SetPointError(point, 0., error);
        }
        iaaGraphs[side][part][multClass] = graph;
      }
      // 这个粒子的 Comparison 存成一张 png
      {
        const TString outdir = Form("../analysisresult/%s/Plots/Yields/Combined", pbpbfolder.Data());
        gSystem->mkdir(outdir, kTRUE);
        cAll->SaveAs(Form("%s/Comparison_%s_%s.png", outdir.Data(), particle[part].Data(), multiplicityNames[multClass].Data()));
      }
      delete cAll;

      // ---- away-side / near-side 产额之比（rPbPb / rPP / rIAA 三条都统一成 away/near）
      //      这里只算并写入 iaafile，画图放到 multClass 循环外统一画 ----
      {
        // 注意方向：rPbPb = Y_Away / Y_Near（原来算的是 near/away）
        TH1D *rPbPb = (TH1D *)pbpbHistAwayClone[part]->Clone(Form("awayOverNear_pbpb_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()));
        rPbPb->Divide(pbpbHistNearClone[part]);
        TH1D *rPP = (TH1D *)pprefHistAway[part]->Clone(Form("awayOverNear_pp_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()));
        rPP->Divide(pprefHistNear[part]);
        TH1D *rIAA = (TH1D *)pbpbHistAway[part]->Clone(Form("awayOverNear_iaa_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()));
        rIAA->Divide(pbpbHistNear[part]);

        // 脱离 iaafile：否则 iaafile->Close() 会把它删掉，而循环外还要用它画图
        rPbPb->SetDirectory(nullptr);
        rPbPb->SetStats(0);
        rPbPb->GetXaxis()->SetRangeUser(1, 8);
        naRatio[part][multClass] = rPbPb;

        iaafile->cd();
        rPbPb->Write(Form("awayOverNear_pbpb_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()), TObject::kOverwrite);
        rPP->Write(Form("awayOverNear_pp_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()), TObject::kOverwrite);
        rIAA->Write(Form("awayOverNear_iaa_%s_%s", particle[part].Data(), multiplicityNames[multClass].Data()), TObject::kOverwrite);
      }
    }

    // ---- IAA 图用到的所有 near/away 直方图 ----
    iaafile->cd();
    for (int ip = 0; ip < 2; ip++) {
      if (pbpbHistNearClone[ip]) // PbPb 原始（未除 ppref）
        pbpbHistNearClone[ip]->Write(Form("pbpbNear_%s", particle[ip].Data()), TObject::kOverwrite);
      if (pbpbHistAwayClone[ip])
        pbpbHistAwayClone[ip]->Write(Form("pbpbAway_%s", particle[ip].Data()), TObject::kOverwrite);
      if (pprefHistNear[ip])
        pprefHistNear[ip]->Write(Form("pprefNear_%s", particle[ip].Data()), TObject::kOverwrite);
      if (pprefHistAway[ip])
        pprefHistAway[ip]->Write(Form("pprefAway_%s", particle[ip].Data()), TObject::kOverwrite);
      if (pbpbHistNear[ip]) // = PbPb / ppref，即 I_AA
        pbpbHistNear[ip]->Write(Form("iaaNear_%s", particle[ip].Data()), TObject::kOverwrite);
      if (pbpbHistAway[ip])
        pbpbHistAway[ip]->Write(Form("iaaAway_%s", particle[ip].Data()), TObject::kOverwrite);
    }

    pbpbHistNearClone[1]->Divide(pbpbHistNearClone[0]);
    pbpbHistAwayClone[1]->Divide(pbpbHistAwayClone[0]);
    pprefHistNear[1]->Divide(pprefHistNear[0]);
    pprefHistAway[1]->Divide(pprefHistAway[0]);
    // LKratio 图对应的直方图（此时 [1]/[0] 已是 Lambda/K0s）
    iaafile->cd();
    pbpbHistNearClone[1]->Write("LKratio_pbpbNear", TObject::kOverwrite);
    pbpbHistAwayClone[1]->Write("LKratio_pbpbAway", TObject::kOverwrite);
    pprefHistNear[1]->Write("LKratio_pprefNear", TObject::kOverwrite);
    pprefHistAway[1]->Write("LKratio_pprefAway", TObject::kOverwrite);
    for (int i = 1; i < 6; i++) {
      std::cout << pprefHistNear[1]->GetBinContent(i) << std::endl;
    }

    float hlk = 1.2 * std::max({pbpbHistNearClone[1]->GetMaximum(), pprefHistAway[1]->GetMaximum(),
                                pprefHistNear[1]->GetMaximum(), pbpbHistAwayClone[1]->GetMaximum()});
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
    pbpbHistNearClone[1]->GetXaxis()->SetRangeUser(1.5, 8);
    pbpbHistNearClone[1]->GetYaxis()->SetRangeUser(0, hlk);
    pbpbHistNearClone[1]->Draw("EP");
    pbpbHistAwayClone[1]->SetMarkerColor(kBlue);
    pbpbHistAwayClone[1]->SetLineColor(kBlue);
    pbpbHistAwayClone[1]->GetXaxis()->SetRangeUser(1.5, 8);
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
    can1->SaveAs(Form("../analysisresult/%s/Plots/Yields/K0s/Default/Corrected/LKratio_%s.png", pbpbfolder.Data(), multiplicityNames[multClass].Data()));
    delete can1;
    iaafile->Close(); // 必须在 multClass 循环内（iaafile 就是在循环里 new 的）
  }

  // 所有中心度、两种粒子的 IAA：左 near-side，右 away-side，绘图区无缝拼接。
  TCanvas *cIAA = new TCanvas("cIAA_allCentrality", "IAA: all centralities", 1400, 650);
  double iaaMin = 0., iaaMax = 1.;
  for (int side = 0; side < 2; side++) {
    for (int part = 0; part < 2; part++) {
      for (int m = 1; m < 7; m++) {
        TGraphErrors *graph = iaaGraphs[side][part][m];
        if (!graph)
          continue;
        for (int point = 0; point < graph->GetN(); point++) {
          const double y = graph->GetPointY(point);
          const double error = graph->GetErrorY(point);
          iaaMin = std::min(iaaMin, y - error);
          iaaMax = std::max(iaaMax, y + error);
        }
      }
    }
  }
  const double iaaSpan = iaaMax - iaaMin;
  const double iaaBottom = iaaMin < 0. ? iaaMin - 0.05 * iaaSpan : 0.;
  const double iaaTop = iaaMax + 0.35 * iaaSpan;
  const double leftMargin = 0.065, rightMargin = 0.02;
  const double split = 0.5 * (1. + leftMargin - rightMargin);
  for (int panel = 0; panel < 2; panel++) {
    const int side = panel == 0 ? 1 : 0;
    cIAA->cd();
    TPad *pad = new TPad(Form("padIAA_%s", side == 0 ? "away" : "near"), "", panel == 0 ? 0. : split, 0., panel == 0 ? split : 1., 1.);
    // 仅保留画布外侧边距，使两个绘图区等宽并共用中间边界。
    pad->SetMargin(panel == 0 ? leftMargin / split : 0., panel == 0 ? 0. : rightMargin / (1. - split), 0.14, 0.07);
    pad->SetBorderMode(0);
    pad->SetTicks(1, 1);
    pad->Draw();
    pad->cd();
    TH1F *frame = pad->DrawFrame(1., iaaBottom, 8., iaaTop);
    frame->SetTitle("");
    frame->GetXaxis()->SetTitle("#font[52]{p}_{T}^{assoc} (GeV/#font[52]{c})");
    frame->GetYaxis()->SetTitle("I_{AA}");
    frame->GetXaxis()->SetTitleSize(0.047);
    frame->GetYaxis()->SetTitleSize(0.052);
    frame->GetXaxis()->SetLabelSize(0.04);
    frame->GetYaxis()->SetLabelSize(0.04);
    frame->GetYaxis()->SetTitleOffset(1.1);
    if (panel == 0)
      frame->GetXaxis()->ChangeLabel(-1, -1., 0.);
    if (panel == 1) {
      frame->GetYaxis()->SetTitle("");
      frame->GetYaxis()->SetLabelSize(0.);
      frame->GetXaxis()->ChangeLabel(1, -1., 0.); // 避免拼接处的 x 轴标签重叠
    }

    TLine *unity = new TLine(1., 1., 8., 1.);
    unity->SetLineColor(kGray + 2);
    unity->SetLineStyle(2);
    unity->Draw();
    for (int m = 1; m < 7; m++) {
      for (int part = 0; part < 2; part++) {
        if (iaaGraphs[side][part][m])
          iaaGraphs[side][part][m]->Draw("PZ SAME");
      }
    }

    TLatex label;
    label.SetNDC();
    label.SetTextFont(42);
    label.SetTextSize(0.039);
    const double labelX = pad->GetLeftMargin() + 0.04;
    label.DrawLatex(labelX, 0.875, side == 0 ? "Away-side, |#Delta#varphi-#pi| < 1.2" : "Near-side, |#Delta#varphi| < 1.0");
    label.SetTextSize(0.031);
    label.DrawLatex(labelX, 0.82, "8 < #font[12]{p}_{T}^{trigg} < 15 GeV/#font[12]{c}");
    label.DrawLatex(labelX, 0.775, Form("|#Delta#eta| < %.1f", etaRange));
    TLegend *legend = side == 0 ? new TLegend(0.63, 0.715, 0.94, 0.90) : new TLegend(0.66, 0.78, 0.94, 0.90);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.032);
    if (side == 0) {
      legend->SetNColumns(2);
      for (int m = 1; m < 7; m++)
        legend->AddEntry(iaaGraphs[side][0][m], multiplicityPave[m].Data(), "p");
    } else {
      for (int part = 0; part < 2; part++)
        legend->AddEntry(iaaGraphs[side][part][1], Form("h-%s", finalNames[part].Data()), "p");
    }
    legend->Draw();
    pad->RedrawAxis();
  }
  const TString iaaOutdir = Form("../analysisresult/%s/Plots/Yields/Combined", pbpbfolder.Data());
  gSystem->mkdir(iaaOutdir, kTRUE);
  cIAA->SaveAs(Form("%s/IAA_allCentrality.png", iaaOutdir.Data()));
  cIAA->SaveAs(Form("%s/IAA_allCentrality.pdf", iaaOutdir.Data()));
  delete cIAA;
  for (int side = 0; side < 2; side++)
    for (int part = 0; part < 2; part++)
      for (int m = 1; m < 7; m++)
        delete iaaGraphs[side][part][m];

  // -------------------------------------------------------------------------
  // 所有中心度的 Near/Away 比值叠在同一张画布上（每个粒子一张，不分割画布）
  // -------------------------------------------------------------------------
  const int mks[6] = {20, 21, 22, 23, 24, 25};
  for (int part = 0; part < 2; part++) {
    TCanvas *cNA = new TCanvas(Form("cNA_%s_all", particle[part].Data()), "", 800, 600);

    // y 范围：所有中心度的点（含误差）
    double ymin = 1e30, ymax = -1e30;
    for (int m = 1; m < 7; m++) {
      TH1D *h = naRatio[part][m];
      if (!h)
        continue;
      for (int ib = 1; ib <= h->GetNbinsX(); ib++) {
        const double v = h->GetBinContent(ib);
        const double e = h->GetBinError(ib);
        if (v == 0. && e == 0.)
          continue;
        ymin = std::min(ymin, v - e);
        ymax = std::max(ymax, v + e);
      }
    }
    if (ymin > ymax) { // 全空保险
      ymin = 0.;
      ymax = 2.;
    }
    const double padY = std::max(0.12 * (ymax - ymin), 1e-6);

    // 轴标题必须在 Draw 之前设（否则不会生效）
    for (int m = 1; m < 7; m++) {
      if (!naRatio[part][m])
        continue;
      naRatio[part][m]->GetYaxis()->SetTitle("Y_{Away}/Y_{Near}");
      naRatio[part][m]->GetXaxis()->SetTitle("#font[52]{p}_{T}^{assoc} (GeV/#font[52]{c})");
      naRatio[part][m]->GetYaxis()->SetTitleFont(42);
      naRatio[part][m]->GetXaxis()->SetTitleFont(42);
      break;
    }

    TLegend *legNA = new TLegend(0.7, 0.60, 0.9, 0.92);
    legNA->SetTextSize(0.032);

    bool drawn = false;
    for (int m = 1; m < 7; m++) {
      TH1D *h = naRatio[part][m];
      if (!h)
        continue;
      h->SetMarkerColor(cols[(m - 1) % 6]);
      h->SetLineColor(cols[(m - 1) % 6]);
      h->SetMarkerStyle(mks[(m - 1) % 6]);
      h->GetYaxis()->SetRangeUser(0.1, ymax + padY);
      if (part == 0)
        h->GetXaxis()->SetRangeUser(1, 8);
      else {
        h->GetYaxis()->SetRangeUser(0.1, 2.);
        h->GetXaxis()->SetRangeUser(2, 8);
      }
      h->Draw(drawn ? "EP same" : "EP");
      drawn = true;
      legNA->AddEntry(h, Form("%s", multiplicityPave[m].Data()), "pl");
    }
    legNA->Draw("same");

    TPaveText *pna = new TPaveText();
    Plotter::SetPaveText(pna, 42, 0.04, 0, 0, 33, 0, 0.55, 0.7, 0.70, 0.90);
    pna->AddText(Form("h-%s", finalNames[part].Data()));
    pna->Draw("same");

    const TString outdir = Form("../analysisresult/%s/Plots/Yields/Combined", pbpbfolder.Data());
    gSystem->mkdir(outdir, kTRUE);
    cNA->SetLogy();
    cNA->SaveAs(Form("%s/AwayNearRatio_%s_allCentrality.png", outdir.Data(), particle[part].Data()));
    std::cout << "[AwayNear] " << particle[part].Data() << " 所有中心度 y-range = ["
              << ymin - padY << ", " << ymax + padY << "]" << std::endl;
    delete cNA;
  }
}
